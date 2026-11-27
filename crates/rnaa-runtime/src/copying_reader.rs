use std::io::{self, Read, Write};

/// Copy exactly the bytes a streaming consumer reads.
pub struct CopyingReader<'a, R, W> {
    pub input: &'a mut R,
    pub output: &'a mut W,
}

impl<R: Read, W: Write> Read for CopyingReader<'_, R, W> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let count = self.input.read(buffer)?;
        self.output.write_all(&buffer[..count])?;
        Ok(count)
    }
}
