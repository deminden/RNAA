//! A thread that turns blocks into gzip members, or members into blocks, in order.
use std::{
    io,
    sync::mpsc::{Receiver, SyncSender, sync_channel},
    thread::JoinHandle,
};

/// Blocks that wait for a worker, and as many that it is done with.
pub(super) const QUEUED: usize = 2;

/// Blocks for the worker, and its results.
type Channels = (SyncSender<Vec<u8>>, Receiver<io::Result<Vec<u8>>>);

pub(super) struct MemberWorker {
    name: &'static str,
    /// Absent once the worker is to end.
    channels: Option<Channels>,
    thread: Option<JoinHandle<()>>,
}

impl MemberWorker {
    /// `turn` is made on the new thread, so that it can hold large tables.
    pub fn start<F>(name: &'static str, turn: fn() -> F) -> io::Result<Self>
    where
        F: FnMut(Vec<u8>) -> io::Result<Vec<u8>> + 'static,
    {
        let (blocks, queue) = sync_channel::<Vec<u8>>(QUEUED);
        let (results, done) = sync_channel(QUEUED);
        let thread = std::thread::Builder::new()
            .name(name.into())
            .spawn(move || {
                let mut turn = turn();
                for block in queue {
                    if results.send(turn(block)).is_err() {
                        break;
                    }
                }
            })?;
        Ok(Self {
            name,
            channels: Some((blocks, done)),
            thread: Some(thread),
        })
    }

    fn stopped(&self) -> io::Error {
        io::Error::other(format!("thread {} stopped", self.name))
    }

    pub fn give(&self, block: Vec<u8>) -> io::Result<()> {
        let sent = self.channels.as_ref().map(|(blocks, _)| blocks.send(block));
        match sent {
            Some(Ok(())) => Ok(()),
            _ => Err(self.stopped()),
        }
    }

    /// The result of the oldest block that was not taken yet.
    pub fn take(&self) -> io::Result<Vec<u8>> {
        let received = self.channels.as_ref().map(|(_, done)| done.recv());
        match received {
            Some(Ok(result)) => result,
            _ => Err(self.stopped()),
        }
    }
}

impl Drop for MemberWorker {
    fn drop(&mut self) {
        self.channels = None;
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}
