//! Preset references against a local copy of the provider's layout.
use super::*;
use crate::{
    refs::source::TEST_GENCODE,
    test_http::{read_request, respond, serve},
};
use std::{
    collections::HashMap,
    io::Write,
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
};

struct Provider {
    requests: Arc<AtomicUsize>,
    stop: Arc<AtomicBool>,
    thread: Option<std::thread::JoinHandle<()>>,
}

impl Provider {
    fn serve(files: Vec<(&'static str, Vec<u8>)>) -> Result<Self> {
        let sums = files
            .iter()
            .map(|(name, data)| {
                use sha2::Digest;
                format!("{}  {name}\n", hex::encode(md5::Md5::digest(data)))
            })
            .collect::<String>();
        let listing = files
            .iter()
            .map(|(name, _)| format!("<a href=\"{name}\">{name}</a>"))
            .collect::<String>();
        let mut served = files
            .into_iter()
            .map(|(name, data)| (name.to_owned(), data))
            .collect::<HashMap<_, _>>();
        served.insert("MD5SUMS".into(), sums.into_bytes());
        served.insert(String::new(), listing.into_bytes());
        let requests = Arc::new(AtomicUsize::new(0));
        let stop = Arc::new(AtomicBool::new(false));
        let (count, stopping) = (Arc::clone(&requests), Arc::clone(&stop));
        let (url, thread) = serve("", move |listener| {
            listener.set_nonblocking(true).unwrap();
            while !stopping.load(Ordering::SeqCst) {
                let Ok((mut stream, _)) = listener.accept() else {
                    std::thread::sleep(std::time::Duration::from_millis(1));
                    continue;
                };
                stream.set_nonblocking(false).unwrap();
                count.fetch_add(1, Ordering::SeqCst);
                let request = read_request(&mut stream);
                let path = request.split_whitespace().nth(1).unwrap();
                let name = path.rsplit('/').next().unwrap();
                let data = &served[name];
                respond(
                    &mut stream,
                    "200 OK",
                    &format!("Content-Length: {}\r\n", data.len()),
                );
                // The client closes connections that it does not need.
                let _ = stream.write_all(data);
            }
        })?;
        TEST_GENCODE.with_borrow_mut(|root| *root = Some(url));
        Ok(Self {
            requests,
            stop,
            thread: Some(thread),
        })
    }

    fn requests(&self) -> usize {
        self.requests.load(Ordering::SeqCst)
    }
}

impl Drop for Provider {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::SeqCst);
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

fn sequence(seed: u32) -> String {
    let mut state = seed;
    (0..300)
        .map(|_| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            b"ACGT"[(state >> 30) as usize] as char
        })
        .collect()
}

fn gtf(transcripts: &[(&str, &str)]) -> Vec<u8> {
    let text = transcripts
        .iter()
        .map(|(tx, gene)| {
            format!("chr1\tHAVANA\ttranscript\t1\t300\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{tx}\"; gene_type \"lncRNA\"; gene_name \"{gene}\";\n")
        })
        .collect::<String>();
    gzip_fixture(text).unwrap()
}

fn provider() -> Result<Provider> {
    let fasta = [("T1.1", "G1.1"), ("ALT1.1", "ALTG1.1"), ("T2.3", "G2.1")]
        .iter()
        .enumerate()
        .map(|(n, (tx, gene))| format!(">{tx}|{gene}|name|\n{}\n", sequence(n as u32 + 1)))
        .collect::<String>();
    let primary = [("T1.1", "G1.1"), ("T2.3", "G2.1")];
    Provider::serve(vec![
        ("gencode.v50.transcripts.fa.gz", gzip_fixture(fasta)?),
        ("gencode.v50.annotation.gtf.gz", gtf(&primary)),
        (
            "gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz",
            gtf(&[primary[0], primary[1], ("ALT1.1", "ALTG1.1")]),
        ),
    ])
}

fn transcripts(bundle: &ReferenceBundle) -> Result<Vec<String>> {
    Ok(kallistors::index::Index::load(&bundle.kallisto_index_path)
        .map_err(|error| anyhow!("{error}"))?
        .transcripts
        .iter()
        .map(|transcript| normalize_feature_id(&transcript.name).into_owned())
        .collect())
}

fn mapping(bundle: &ReferenceBundle) -> Result<StageManifest> {
    Ok(serde_json::from_slice(&fs::read(&bundle.manifest_path)?)?)
}

#[test]
fn a_preset_keeps_annotated_transcripts_and_is_not_fetched_again() -> Result<()> {
    if ran_in_own_process(
        module_path!(),
        "a_preset_keeps_annotated_transcripts_and_is_not_fetched_again",
    )? {
        return Ok(());
    }
    let (_root, paths, db, mut config) = local_project()?;
    config.refs = Default::default();
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let provider = provider()?;
    let first = prepare_reference(&paths, &db, &config)?;
    assert_eq!(first.id, "human_gencode_v50_annotated_v1");
    assert_eq!(transcripts(&first)?, ["T1", "T2"]);
    let manifest = mapping(&first)?;
    let selection = &manifest.parameters["annotated_transcripts"];
    assert_eq!(selection["source_transcripts"], 3);
    assert_eq!(selection["removed_transcripts"], 1);
    assert_eq!(selection["removed_examples"], json!(["ALT1"]));
    assert_eq!(manifest.parameters["mapping"]["unmapped_transcripts"], 0);
    assert!(
        !paths.transfers_dir.join("refs").exists()
            || walkdir::WalkDir::new(paths.transfers_dir.join("refs"))
                .into_iter()
                .filter_map(Result::ok)
                .all(|entry| !entry.file_type().is_file())
    );

    // Later commands use the verified reference without the provider.
    let asked = provider.requests();
    let second = ensure_reference(&paths, &db, &config)?;
    assert_eq!(second.kallisto_index_path, first.kallisto_index_path);
    assert_eq!(provider.requests(), asked);
    // `refs prepare` still checks what the provider offers.
    prepare_reference(&paths, &db, &config)?;
    assert!(provider.requests() > asked);

    // A changed setting is a different reference with every transcript.
    config.refs.include_alt = true;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let complete = ensure_reference(&paths, &db, &config)?;
    assert_eq!(transcripts(&complete)?, ["T1", "ALT1", "T2"]);
    assert_eq!(
        mapping(&complete)?.parameters["mapping"]["unmapped_transcripts"],
        0
    );

    // A damaged reference is not trusted, and the provider is asked again.
    drop(provider);
    assert!(ensure_reference(&paths, &db, &config).is_ok());
    let index = &complete.kallisto_index_path;
    let mut permissions = fs::metadata(index)?.permissions();
    #[allow(clippy::permissions_set_readonly_false)]
    permissions.set_readonly(false);
    fs::set_permissions(index, permissions)?;
    fs::write(index, b"damaged")?;
    assert!(ensure_reference(&paths, &db, &config).is_err());
    Ok(())
}
