use super::*;

#[test]
fn changed_read_content_lane_multiplicity_and_reference_cannot_reuse_the_shared_fit() {
    for change in ["content", "lane", "reference"] {
        let root = tempfile::tempdir().unwrap();
        let shared = root.path().join("shared");
        let a = root.path().join("a");
        let b = root.path().join("b");
        let first = prepare(&a, &shared);
        let second = prepare(&b, &shared);
        quantify(&a, "180");
        let original = head(&first);
        if change == "reference" {
            let path = b.join("source.fa");
            let mut data = fs::read(&path).unwrap();
            let offset = data.iter().position(|b| *b == b'\n').unwrap() + 1;
            data[offset] = if data[offset] == b'A' { b'C' } else { b'A' };
            fs::write(path, data).unwrap();
        } else {
            let mut raw = second
                .list_artifacts()
                .unwrap()
                .into_iter()
                .find(|a| a.kind == ArtifactKind::FastqSingle)
                .unwrap();
            if change == "lane" {
                raw.path = b.join("raw/RUN1/lane2.fastq").display().to_string();
                fs::create_dir_all(Path::new(&raw.path).parent().unwrap()).unwrap();
                fs::write(&raw.path, fixture::reads()).unwrap();
            } else {
                fs::write(&raw.path, fixture::altered_reads()).unwrap();
            }
            raw.checksum = compute_sha256(Path::new(&raw.path)).unwrap();
            raw.bytes = fs::metadata(&raw.path).unwrap().len();
            second.record_artifact(&raw).unwrap();
        }
        quantify(&b, "180");
        let m = manifest(&second);
        assert!(m.parameters.get("shared_result").is_none(), "{change}");
        assert_ne!(
            head(&second).request_sha256,
            original.request_sha256,
            "{change}"
        );
        assert!(
            second.verify_generation_head(&head(&second)).unwrap(),
            "{change}"
        );
    }
}
