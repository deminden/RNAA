//! Loopback HTTP fixtures with bounded request waits.
use std::{
    io::{self, BufRead, BufReader, Write},
    net::{TcpListener, TcpStream},
    thread::{self, JoinHandle},
    time::Duration,
};

pub(crate) fn serve(
    path: &str,
    worker: impl FnOnce(TcpListener) + Send + 'static,
) -> io::Result<(String, JoinHandle<()>)> {
    let listener = TcpListener::bind("127.0.0.1:0")?;
    let url = format!("http://{}{path}", listener.local_addr()?);
    Ok((url, thread::spawn(move || worker(listener))))
}

pub(crate) fn accept(listener: &TcpListener, timeout: u64) -> (TcpStream, String) {
    let timeout = Duration::from_secs(timeout);
    let mut stream =
        rnaa_storage::test_io::accept_tcp(listener, timeout).expect("HTTP fixture connection");
    stream.set_read_timeout(Some(timeout)).unwrap();
    let request = read_request(&mut stream);
    (stream, request)
}

pub(crate) fn read_request(stream: &mut TcpStream) -> String {
    let mut reader = BufReader::new(stream);
    let mut request = String::new();
    let mut line = String::new();
    loop {
        line.clear();
        assert!(
            reader.read_line(&mut line).unwrap() > 0,
            "incomplete HTTP request"
        );
        if line == "\r\n" {
            return request;
        }
        request.push_str(&line);
    }
}

pub(crate) fn respond(stream: &mut TcpStream, status: &str, headers: &str) {
    write!(
        stream,
        "HTTP/1.1 {status}\r\nConnection: close\r\n{headers}\r\n"
    )
    .unwrap();
}
