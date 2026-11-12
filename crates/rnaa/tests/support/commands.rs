use std::{
    path::Path,
    process::{Command, Output},
};

pub fn command(root: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(root)
        .args(args)
        .output()
        .unwrap()
}
pub fn success(root: &Path, args: &[&str]) {
    let result = command(root, args);
    let detail = if result.status.success() {
        String::new()
    } else {
        use std::io::{Read, Seek, SeekFrom};
        let mut tail = Vec::new();
        if let Ok(mut file) =
            std::fs::File::open(root.join("logs").join(format!("{}.log", args[0])))
        {
            if let Ok(meta) = file.metadata() {
                let _ = file.seek(SeekFrom::Start(meta.len().saturating_sub(65536)));
            }
            let _ = file.take(65536).read_to_end(&mut tail);
        }
        String::from_utf8_lossy(&tail).into_owned()
    };
    assert!(
        result.status.success(),
        "{args:?}: {}\n{}\n{detail}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
}
