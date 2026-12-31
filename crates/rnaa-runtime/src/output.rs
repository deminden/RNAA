//! Messages and tables on the standard streams.
//!
//! `println!` of the standard library panics if the reader of a pipe has gone, as in
//! `rnaa status | head`. The default action of SIGPIPE would be worse: it would end a
//! command in the middle of its work. Here a command goes on, and its output is dropped.
use std::{
    fmt::Arguments,
    io::{self, ErrorKind, Write},
};

/// The standard output, or nothing after its reader has gone.
pub struct Stdout(io::StdoutLock<'static>);

pub fn stdout() -> Stdout {
    Stdout(io::stdout().lock())
}

impl Write for Stdout {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        unless_closed(self.0.write(bytes), bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        unless_closed(self.0.flush(), ())
    }
}

fn unless_closed<T>(result: io::Result<T>, otherwise: T) -> io::Result<T> {
    match result {
        Err(error) if error.kind() == ErrorKind::BrokenPipe => Ok(otherwise),
        result => result,
    }
}

#[doc(hidden)]
pub fn print(text: Arguments<'_>) {
    if let Err(error) = unless_closed(io::stdout().lock().write_fmt(text), ()) {
        panic!("failed printing to stdout: {error}");
    }
}

#[doc(hidden)]
pub fn print_error(text: Arguments<'_>) {
    if let Err(error) = unless_closed(io::stderr().lock().write_fmt(text), ()) {
        panic!("failed printing to stderr: {error}");
    }
}

/// As in the standard library, but a closed pipe is no error.
#[macro_export]
macro_rules! println {
    () => { $crate::println!("") };
    ($($text:tt)*) => {
        // Tests capture only what the standard macros print.
        if cfg!(test) {
            ::std::println!($($text)*)
        } else {
            $crate::output::print(::std::format_args!("{}\n", ::std::format_args!($($text)*)))
        }
    };
}

/// As in the standard library, but a closed pipe is no error.
#[macro_export]
macro_rules! eprintln {
    () => { $crate::eprintln!("") };
    ($($text:tt)*) => {
        if cfg!(test) {
            ::std::eprintln!($($text)*)
        } else {
            $crate::output::print_error(::std::format_args!("{}\n", ::std::format_args!($($text)*)))
        }
    };
}
