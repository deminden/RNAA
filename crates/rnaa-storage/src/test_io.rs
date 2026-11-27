//! Bounded listener waits for loopback and subprocess fixtures.
use std::{
    io,
    net::{TcpListener, TcpStream},
    time::{Duration, Instant},
};

#[cfg(unix)]
pub fn accept_tcp(listener: &TcpListener, timeout: Duration) -> io::Result<TcpStream> {
    listener.set_nonblocking(true)?;
    let stream = accept_ready(listener, timeout, || listener.accept())?;
    stream.set_nonblocking(false)?;
    Ok(stream)
}

#[cfg(not(unix))]
pub fn accept_tcp(listener: &TcpListener, timeout: Duration) -> io::Result<TcpStream> {
    listener.set_nonblocking(true)?;
    let started = Instant::now();
    loop {
        match listener.accept() {
            Ok((stream, _)) => {
                stream.set_nonblocking(false)?;
                return Ok(stream);
            }
            Err(error) if error.kind() == io::ErrorKind::WouldBlock => {
                if started.elapsed() >= timeout {
                    return Err(io::ErrorKind::TimedOut.into());
                }
                rnaa_runtime::test_wait::poll();
            }
            Err(error) => return Err(error),
        }
    }
}

#[cfg(unix)]
pub fn accept_unix(
    listener: &std::os::unix::net::UnixListener,
    timeout: Duration,
) -> io::Result<std::os::unix::net::UnixStream> {
    listener.set_nonblocking(true)?;
    let stream = accept_ready(listener, timeout, || listener.accept())?;
    stream.set_nonblocking(false)?;
    Ok(stream)
}

#[cfg(unix)]
fn accept_ready<S, A>(
    listener: &impl std::os::fd::AsFd,
    timeout: Duration,
    mut accept: impl FnMut() -> io::Result<(S, A)>,
) -> io::Result<S> {
    use std::os::fd::AsRawFd;
    let socket = listener.as_fd();
    let mut fd = libc::pollfd {
        fd: socket.as_raw_fd(),
        events: libc::POLLIN,
        revents: 0,
    };
    let started = Instant::now();
    while started.elapsed() < timeout {
        let remaining = timeout.saturating_sub(started.elapsed());
        let ms = i32::try_from(remaining.as_nanos().div_ceil(1_000_000)).unwrap_or(i32::MAX);
        // SAFETY: the borrowed socket and the single poll entry live through the call.
        match unsafe { libc::poll(&mut fd, 1, ms) } {
            0 => break,
            -1 => {
                let error = io::Error::last_os_error();
                if error.kind() != io::ErrorKind::Interrupted {
                    return Err(error);
                }
            }
            _ => match accept() {
                Ok((stream, _)) => return Ok(stream),
                Err(error)
                    if matches!(
                        error.kind(),
                        io::ErrorKind::Interrupted | io::ErrorKind::WouldBlock
                    ) => {}
                Err(error) => return Err(error),
            },
        }
    }
    Err(io::ErrorKind::TimedOut.into())
}
