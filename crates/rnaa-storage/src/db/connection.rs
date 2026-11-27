//! Count successful catalog preparations at the query boundary.
use rnaa_runtime::metrics::{self, Counter};
use rusqlite::{
    Batch, CachedStatement, OpenFlags, Params, Result, Row, Statement, TransactionBehavior,
    fallible_iterator::FallibleIterator, ffi, trace::TraceEventCodes,
};
use std::{ops::Deref, path::Path, ptr, time::Duration};

#[derive(Debug)]
pub(crate) struct Connection(rusqlite::Connection);

impl Connection {
    pub(crate) fn open(path: impl AsRef<Path>) -> Result<Self> {
        Self::observe(rusqlite::Connection::open(path)?)
    }

    pub(crate) fn open_with_flags(path: impl AsRef<Path>, flags: OpenFlags) -> Result<Self> {
        Self::observe(rusqlite::Connection::open_with_flags(path, flags)?)
    }

    #[cfg(test)]
    pub(crate) fn open_in_memory() -> Result<Self> {
        Self::observe(rusqlite::Connection::open_in_memory()?)
    }

    fn observe(mut connection: rusqlite::Connection) -> Result<Self> {
        connection.trace_v2(
            TraceEventCodes::SQLITE_TRACE_STMT,
            Some(|_: rusqlite::trace::TraceEvent<'_>| metrics::inc(Counter::SqliteStatements)),
        )?;
        metrics::inc(Counter::SqliteConnectionsOpened);
        Ok(Self(connection))
    }

    pub(crate) fn busy_timeout(&self, duration: Duration) -> Result<()> {
        self.0.busy_timeout(duration)
    }

    pub(crate) fn is_autocommit(&self) -> bool {
        self.0.is_autocommit()
    }

    pub(crate) fn prepare(&self, sql: &str) -> Result<Statement<'_>> {
        self.0.prepare(sql).inspect(|_| note_prepare())
    }

    pub(crate) fn prepare_cached(&self, sql: &str) -> Result<CachedStatement<'_>> {
        let before = self.prepared_count();
        let statement = self.0.prepare_cached(sql)?;
        // A cache checkout keeps the SQLite handle alive. On a miss a new
        // handle is present until the returned statement is dropped, at
        // which point rusqlite can evict an older cache entry.
        if self.prepared_count() > before {
            note_prepare();
        }
        Ok(statement)
    }

    fn prepared_count(&self) -> usize {
        // SAFETY: The raw handle is live for this borrow. rusqlite connections
        // are not Sync and no operation runs while we walk their statements.
        unsafe {
            let db = self.0.handle();
            let mut statement = ffi::sqlite3_next_stmt(db, ptr::null_mut());
            let mut count = 0;
            while !statement.is_null() {
                count += 1;
                statement = ffi::sqlite3_next_stmt(db, statement);
            }
            count
        }
    }

    pub(crate) fn execute(&self, sql: &str, params: impl Params) -> Result<usize> {
        self.prepare(sql)?.execute(params)
    }

    pub(crate) fn execute_cached(&self, sql: &str, params: impl Params) -> Result<usize> {
        self.prepare_cached(sql)?.execute(params)
    }

    pub(crate) fn query_row<T>(
        &self,
        sql: &str,
        params: impl Params,
        f: impl FnOnce(&Row<'_>) -> Result<T>,
    ) -> Result<T> {
        self.prepare(sql)?.query_row(params, f)
    }

    pub(crate) fn query_collect<T, C: FromIterator<T>>(
        &self,
        sql: &str,
        params: impl Params,
        decode: impl FnMut(&Row<'_>) -> anyhow::Result<T>,
    ) -> anyhow::Result<C> {
        self.prepare(sql)?.query_and_then(params, decode)?.collect()
    }

    pub(crate) fn query_optional_cached<T>(
        &self,
        sql: &str,
        params: impl Params,
        decode: impl FnOnce(&Row<'_>) -> anyhow::Result<T>,
    ) -> anyhow::Result<Option<T>> {
        let mut statement = self.prepare_cached(sql)?;
        statement.query(params)?.next()?.map(decode).transpose()
    }

    /// Size known catalog fields from SQLite's stored lengths, without
    /// loading the text or blob values. The SQL fragments are schema literals.
    pub(crate) fn catalog_rows_bytes(
        &self,
        tables: &[(&str, &str, u64, &str)],
        params: impl Params,
    ) -> anyhow::Result<u64> {
        use anyhow::Context;
        use std::fmt::Write;

        let mut sql = String::from("SELECT ");
        for (index, (source, columns, overhead, filter)) in tables.iter().enumerate() {
            if index != 0 {
                sql.push(',');
            }
            write!(sql, "(SELECT COALESCE(SUM({overhead}")?;
            for column in columns.split(',') {
                write!(sql, "+COALESCE(octet_length({column}),0)")?;
            }
            write!(sql, "),0) FROM {source}{filter})")?;
        }
        self.query_optional_cached(&sql, params, |row| {
            (0..tables.len()).try_fold(0u64, |total, column| {
                let bytes = u64::try_from(row.get::<_, i64>(column)?)?;
                total
                    .checked_add(bytes)
                    .context("catalog row size overflow")
            })
        })?
        .context("catalog size query returned no row")
    }

    pub(crate) fn execute_batch(&self, sql: &str) -> Result<()> {
        let mut batch = Batch::new(&self.0, sql);
        while let Some(mut statement) = batch.next()? {
            note_prepare();
            // Match rusqlite's execute_batch, including PRAGMAs that return rows.
            statement.raw_query().next()?;
        }
        Ok(())
    }

    pub(crate) fn begin(&self, behavior: TransactionBehavior) -> Result<Transaction<'_>> {
        self.execute_batch(match behavior {
            TransactionBehavior::Deferred => "BEGIN DEFERRED",
            TransactionBehavior::Immediate => "BEGIN IMMEDIATE",
            TransactionBehavior::Exclusive => "BEGIN EXCLUSIVE",
            _ => unreachable!("unknown SQLite transaction behavior"),
        })?;
        Ok(Transaction(self))
    }
}

fn note_prepare() {
    metrics::inc(Counter::SqliteStatementsPrepared);
}

/// Use the counted connection for transaction control as well as its queries.
pub(crate) struct Transaction<'conn>(&'conn Connection);

impl Deref for Transaction<'_> {
    type Target = Connection;

    fn deref(&self) -> &Connection {
        self.0
    }
}

impl Transaction<'_> {
    pub(crate) fn commit(self) -> Result<()> {
        self.execute_batch("COMMIT")
    }
}

impl Drop for Transaction<'_> {
    fn drop(&mut self) {
        if !self.is_autocommit() {
            let _ = self.execute_batch("ROLLBACK");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::Result;

    #[test]
    fn prepares_are_counted_before_execution_and_cache_hits_are_free() -> Result<()> {
        // Isolate the process-wide counters from the concurrent test suite.
        if rnaa_runtime::test_wait::ran_in_own_process(
            module_path!(),
            "prepares_are_counted_before_execution_and_cache_hits_are_free",
        )? {
            return Ok(());
        }

        let connection = Connection::open_in_memory()?;
        let before = metrics::CounterSnapshot::now();
        let counts = || {
            let current = metrics::CounterSnapshot::now().since(&before);
            (
                current.sqlite_statements_prepared,
                current.sqlite_statements,
            )
        };
        drop(connection.prepare("SELECT 1")?);
        assert_eq!(counts(), (1, 0));
        for value in 0..3 {
            let observed: i64 = connection
                .prepare_cached("SELECT ?1")?
                .query_row([value], |row| row.get(0))?;
            assert_eq!(observed, value);
        }
        assert_eq!(counts(), (2, 3));
        let outstanding = connection.prepare_cached("SELECT ?1")?;
        drop(connection.prepare_cached("SELECT ?1")?);
        drop(outstanding);
        assert_eq!(counts(), (3, 3));
        assert!(connection.prepare("SELECT FROM").is_err());
        assert_eq!(counts(), (3, 3));

        connection.execute_batch("CREATE TABLE t(x); INSERT INTO t VALUES (1);")?;
        {
            let transaction = connection.begin(TransactionBehavior::Deferred)?;
            transaction.execute("INSERT INTO t VALUES (2)", [])?;
        }
        let rows: i64 = connection.query_row("SELECT count(*) FROM t", [], |row| row.get(0))?;
        assert_eq!(rows, 1);
        assert_eq!(counts(), (9, 9));

        connection.execute_batch(
            "CREATE TABLE sizes (owner INTEGER, label TEXT, payload TEXT);
             INSERT INTO sizes VALUES (1, 'µ', NULL), (2, 'skip', 'irrelevant');",
        )?;
        let (prepares, statements) = counts();
        let bytes = connection.catalog_rows_bytes(
            &[
                ("sizes", "label,payload", 64, " WHERE owner=?1"),
                ("t", "x", 32, ""),
            ],
            [1],
        )?;
        assert_eq!(bytes, (64 + 2) + (32 + 1));
        assert_eq!(counts(), (prepares + 1, statements + 1));
        Ok(())
    }
}
