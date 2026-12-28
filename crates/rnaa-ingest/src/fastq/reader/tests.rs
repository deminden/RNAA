use super::*;
use crate::bounded_line::read_line;
use rnaa_storage::error::condition;
use std::{
    io::{Cursor, Read},
    sync::atomic::{AtomicBool, Ordering::Relaxed},
    time::Duration,
};

#[test]
fn streamed_mate_ids_keep_exact_token_bytes_across_refills() -> Result<()> {
    for (header, framed) in [
        ("@id/1\r\n", "@id\n"),
        ("@id/2 comment\n", "@id\n"),
        ("@id suffix/1\tcomment\n", "@id suffix\n"),
        ("@id/12\n", "@id/12\n"),
    ] {
        for width in [1, 2, 3, 7] {
            let mut input = BufReader::with_capacity(width, header.as_bytes());
            let mut pairing = Sha256::new();
            let mut token = Vec::new();
            read_metadata(
                &mut input,
                64,
                &mut token,
                Some(&mut pairing),
                &Fence::never(),
                |_, retained| {
                    assert_eq!(retained, 1);
                    Ok(())
                },
            )?;
            assert_eq!(pairing.finalize(), Sha256::digest(framed));
            assert_eq!(token, b"@");
        }
    }
    Ok(())
}

#[test]
fn elided_metadata_rejects_invalid_utf8_across_input_chunks() -> Result<()> {
    for line in [
        b"+ note \xf0\x9f\x8c\x8d\r\n".as_slice(),
        b"+ note \xf0\x9f\xff\x8d\r\n",
    ] {
        for width in [1, 2, 3, 7, 8192] {
            let mut input = BufReader::with_capacity(width, line);
            let mut token = Vec::new();
            let result = read_metadata(
                &mut input,
                64,
                &mut token,
                None,
                &Fence::never(),
                |_, stored| {
                    assert_eq!(stored, 1);
                    Ok(())
                },
            );
            if std::str::from_utf8(line).is_ok() {
                assert_eq!(result?, (line.len(), line.len() as u64 - 1));
                assert_eq!(token, b"+");
            } else {
                assert_eq!(
                    condition(&result.unwrap_err()),
                    Some(Condition::InvalidInput)
                );
            }
        }
    }
    Ok(())
}

#[test]
fn cancellation_interrupts_one_long_fastq_line() {
    struct CancelPartway<'a> {
        bytes: Cursor<Vec<u8>>,
        cancelled: &'a AtomicBool,
    }
    impl Read for CancelPartway<'_> {
        fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
            let count = self.bytes.read(buffer)?;
            if self.bytes.position() >= 64 * 1024 {
                self.cancelled.store(true, Relaxed);
            }
            Ok(count)
        }
    }
    let cancelled = AtomicBool::new(false);
    let mut input = BufReader::new(CancelPartway {
        bytes: Cursor::new(vec![b'A'; 1024 * 1024]),
        cancelled: &cancelled,
    });
    let probe = || {
        if cancelled.load(Relaxed) {
            return Err(tag(
                anyhow!("cancelled in long FASTQ line"),
                Condition::Cancelled,
            ));
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let mut line = Vec::new();
    let error = read_line(&mut input, 1024 * 1024, &mut line, &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(line.len() <= 64 * 1024);
}
