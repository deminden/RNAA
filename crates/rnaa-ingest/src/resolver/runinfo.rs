//! Run descriptions from NCBI, used when ENA keeps returning an empty answer.
use super::*;
use std::io::Read;

const RUNINFO_URL: &str = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo";
const MAX_BODY: u64 = 1024 * 1024;

/// NCBI columns and the names of the same fields in an ENA report.
const FIELDS: [(&str, &str); 16] = [
    ("Run", "run_accession"),
    ("BioProject", "study_accession"),
    ("SRAStudy", "secondary_study_accession"),
    ("BioSample", "sample_accession"),
    ("Sample", "secondary_sample_accession"),
    ("Experiment", "experiment_accession"),
    ("LibraryLayout", "library_layout"),
    ("LibraryStrategy", "library_strategy"),
    ("LibrarySource", "library_source"),
    ("LibrarySelection", "library_selection"),
    ("Platform", "instrument_platform"),
    ("Model", "instrument_model"),
    ("ScientificName", "scientific_name"),
    ("TaxID", "tax_id"),
    ("spots", "read_count"),
    ("bases", "base_count"),
];

pub(super) fn fetch(client: &Client, run: &str) -> Result<String> {
    let mut url = reqwest::Url::parse(RUNINFO_URL)?;
    url.query_pairs_mut().append_pair("acc", run);
    let response = client
        .get(url)
        .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
        .send()
        .and_then(reqwest::blocking::Response::error_for_status)
        .context("NCBI run lookup failed")?;
    let mut body = String::new();
    response.take(MAX_BODY + 1).read_to_string(&mut body)?;
    if body.len() as u64 > MAX_BODY {
        bail!("NCBI run lookup exceeds its response limit");
    }
    Ok(body)
}

/// `None` when NCBI does not know the run either.
pub(super) fn parse(body: &str, project_id: &str, run: &str) -> Result<Option<RunRecord>> {
    let mut reader = ReaderBuilder::new().from_reader(body.trim().as_bytes());
    let columns = reader.headers()?.clone();
    for record in reader.records() {
        let record = record.context("invalid NCBI run table")?;
        let value = |name: &str| {
            let index = columns.iter().position(|column| column == name)?;
            record.get(index).filter(|value| !value.is_empty())
        };
        if value("Run") != Some(run) {
            continue;
        }
        let row = FIELDS
            .iter()
            .filter_map(|&(ncbi, ena)| Some((ena.to_owned(), Value::from(value(ncbi)?))))
            .chain([("metadata_source".into(), Value::from("NCBI"))])
            .collect();
        return parse_row_map(project_id, row).map(Some);
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ncbi_rows_become_the_same_record_as_an_ena_report() -> Result<()> {
        let table = "Run,spots,bases,Experiment,LibraryStrategy,LibraryLayout,Platform,Model,SRAStudy,BioProject,Sample,BioSample,ScientificName\n\
                     SRR2,1,2,SRX2,RNA-Seq,SINGLE,ILLUMINA,HiSeq,SRP1,PRJ1,SRS2,SAMN2,Homo sapiens\n\
                     SRR1,10,2020,SRX1,RNA-Seq,PAIRED,ILLUMINA,HiSeq,SRP1,PRJ1,SRS1,SAMN1,Homo sapiens\n\n";
        let run = parse(table, "project", "SRR1")?.context("run missing")?;
        let ena = parse_row_map(
            "project",
            serde_json::from_value(json!({
                "run_accession":"SRR1","study_accession":"PRJ1",
                "secondary_study_accession":"SRP1","sample_accession":"SAMN1",
                "secondary_sample_accession":"SRS1","experiment_accession":"SRX1",
                "library_layout":"PAIRED","library_strategy":"RNA-Seq",
                "instrument_platform":"ILLUMINA","instrument_model":"HiSeq",
                "scientific_name":"Homo sapiens","read_count":"10","base_count":"2020",
                "metadata_source":"NCBI"
            }))?,
        )?;
        assert_eq!(run.metadata, ena.metadata);
        assert_eq!(run.library_layout, LibraryLayout::Paired);
        assert_eq!(run.study_accession, ena.study_accession);
        assert_eq!(run.sample_accession, ena.sample_accession);
        assert!(run.remote_files.is_empty());
        for unknown in ["", "\n", "Run,spots\n"] {
            assert!(parse(unknown, "project", "SRR1")?.is_none());
        }
        Ok(())
    }
}
