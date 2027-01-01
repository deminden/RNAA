//! Reads that go from one step to the next in memory: from extraction to trimming, and
//! from trimming to mapping.
//!
//! One thread writes both mates, and the next step reads them as it likes, sometimes much
//! of one mate before the other, and the text of one mate can be much longer. So a writer
//! waits only while the reader has something to read of each mate that is not at its end.
//! Otherwise both would wait for each other.
use std::{
    collections::VecDeque,
    io::{self, BufRead, Read},
    sync::{Arc, Condvar, Mutex, MutexGuard},
};

/// Two steps that reads go between.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Link {
    /// Text of one mate that waits at most, unless the reader needs the other mate.
    pub waiting_bytes: usize,
    /// What the reader reports if the writer stops too early.
    pub cut_off: &'static str,
}

impl Link {
    pub const TO_TRIMMING: Self = Self {
        waiting_bytes: 2 * 1024 * 1024,
        cut_off: "extraction ended before all reads were decoded",
    };
    pub const TO_MAPPING: Self = Self {
        waiting_bytes: 16 * 1024 * 1024,
        cut_off: "trimming ended before all reads were mapped",
    };
}

#[derive(Debug, Default)]
struct Mate {
    blocks: VecDeque<Vec<u8>>,
    waiting: usize,
    written: u64,
    ended: bool,
    /// Nobody reads this mate any more. The other one may still be read.
    unread: bool,
}

#[derive(Debug, Default)]
struct State {
    mates: Vec<Mate>,
    /// The writer stopped without the regular end.
    writer_gone: bool,
    /// Blocks that were written or read.
    moves: u64,
    /// Both sides are to give up, as nothing moves any more.
    ended: bool,
}

#[derive(Debug)]
struct Pipe {
    link: Link,
    state: Mutex<State>,
    changed: Condvar,
}

impl Pipe {
    fn state(&self) -> MutexGuard<'_, State> {
        self.state.lock().expect("live reads")
    }

    fn wait<'a>(&self, state: MutexGuard<'a, State>) -> MutexGuard<'a, State> {
        self.changed.wait(state).expect("live reads")
    }
}

/// Both ends for one or two mates.
pub(crate) fn pipe(link: Link, mates: usize) -> (Vec<LiveWriter>, Vec<LiveReader>, Written) {
    let pipe = Arc::new(Pipe {
        link,
        state: Mutex::default(),
        changed: Condvar::new(),
    });
    pipe.state().mates.resize_with(mates, Mate::default);
    let writer = |mate| LiveWriter {
        pipe: Arc::clone(&pipe),
        mate,
    };
    let reader = |mate| LiveReader {
        pipe: Arc::clone(&pipe),
        mate,
        block: Vec::new(),
        position: 0,
    };
    (
        (0..mates).map(writer).collect(),
        (0..mates).map(reader).collect(),
        Written(Arc::clone(&pipe)),
    )
}

/// What passed between the two steps, and a way to end them.
pub(crate) struct Written(Arc<Pipe>);

impl Written {
    /// The bytes of each mate; 0 for one that does not exist.
    pub fn bytes(&self) -> [u64; 2] {
        let state = self.0.state();
        std::array::from_fn(|mate| state.mates.get(mate).map_or(0, |mate| mate.written))
    }

    pub fn moves(&self) -> u64 {
        self.0.state().moves
    }

    /// Let both sides fail where they wait.
    pub fn end(&self) {
        self.0.state().ended = true;
        self.0.changed.notify_all();
    }
}

pub(crate) struct LiveWriter {
    pipe: Arc<Pipe>,
    mate: usize,
}

impl LiveWriter {
    pub fn send(&self, block: Vec<u8>) -> io::Result<()> {
        if block.is_empty() {
            return Ok(());
        }
        let mut state = self.pipe.state();
        loop {
            if state.mates[self.mate].unread || state.ended {
                return Err(io::ErrorKind::BrokenPipe.into());
            }
            let full = state.mates[self.mate].waiting >= self.pipe.link.waiting_bytes;
            let hungry = state
                .mates
                .iter()
                .any(|mate| mate.blocks.is_empty() && !mate.ended);
            if !full || hungry {
                break;
            }
            state = self.pipe.wait(state);
        }
        let mate = &mut state.mates[self.mate];
        mate.waiting += block.len();
        mate.written += block.len() as u64;
        mate.blocks.push_back(block);
        state.moves += 1;
        self.pipe.changed.notify_all();
        Ok(())
    }

    /// The regular end.
    pub fn finish(self) {
        self.pipe.state().mates[self.mate].ended = true;
    }
}

impl Drop for LiveWriter {
    fn drop(&mut self) {
        let mut state = self.pipe.state();
        state.writer_gone |= !state.mates[self.mate].ended;
        self.pipe.changed.notify_all();
    }
}

#[derive(Debug)]
pub(crate) struct LiveReader {
    pipe: Arc<Pipe>,
    mate: usize,
    block: Vec<u8>,
    position: usize,
}

impl BufRead for LiveReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.position == self.block.len() {
            self.block = Vec::new();
            self.position = 0;
            let mut state = self.pipe.state();
            loop {
                if state.writer_gone || state.ended {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        self.pipe.link.cut_off,
                    ));
                }
                let mate = &mut state.mates[self.mate];
                if let Some(block) = mate.blocks.pop_front() {
                    mate.waiting -= block.len();
                    self.block = block;
                    state.moves += 1;
                    self.pipe.changed.notify_all();
                    break;
                }
                if mate.ended {
                    break;
                }
                state = self.pipe.wait(state);
            }
        }
        Ok(&self.block[self.position..])
    }

    fn consume(&mut self, count: usize) {
        self.position += count;
    }
}

impl Read for LiveReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let count = self.fill_buf()?.read(output)?;
        self.consume(count);
        Ok(count)
    }
}

impl Drop for LiveReader {
    fn drop(&mut self) {
        self.pipe.state().mates[self.mate].unread = true;
        self.pipe.changed.notify_all();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::thread;

    #[test]
    fn one_mate_can_be_read_long_before_the_other() {
        let (writers, readers, written) = pipe(Link::TO_MAPPING, 2);
        const BLOCKS: usize = 300;
        thread::scope(|scope| {
            scope.spawn(move || {
                for number in 0..BLOCKS {
                    for writer in &writers {
                        writer.send(vec![number as u8; 256 * 1024]).unwrap();
                    }
                }
                writers.into_iter().for_each(LiveWriter::finish);
            });
            // Together far more than may wait.
            for mut reader in readers {
                let mut text = Vec::new();
                reader.read_to_end(&mut text).unwrap();
                assert_eq!(text.len(), BLOCKS * 256 * 1024);
                assert!(text.chunks(256 * 1024).zip(0..).all(|(block, number)| {
                    block.iter().all(|&byte| byte == number as usize as u8)
                }));
            }
        });
        assert_eq!(written.bytes(), [(BLOCKS * 256 * 1024) as u64; 2]);
    }

    #[test]
    fn each_side_learns_that_the_other_is_gone() {
        let (mut writers, mut readers, _) = pipe(Link::TO_MAPPING, 1);
        writers[0].send(b"@r".to_vec()).unwrap();
        writers.clear();
        let error = readers[0].read_to_end(&mut Vec::new()).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
        let (writers, mut readers, _) = pipe(Link::TO_MAPPING, 2);
        let [first, second] = <[_; 2]>::try_from(writers).ok().unwrap();
        first.send(vec![1]).unwrap();
        first.finish();
        drop(readers.remove(0));
        second.send(vec![1]).unwrap();
        second.finish();
        let (writers, readers, _) = pipe(Link::TO_MAPPING, 1);
        drop(readers);
        let error = writers[0].send(vec![1]).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::BrokenPipe);
    }
}
