//! Full typed scientific requests, indexed independently of physical file paths.
use crate::{Database, Fence, fingerprint::StageRequest};
use anyhow::{Result, bail};
use rusqlite::params;
use serde::Serialize;
use serde_json::Value;

pub(super) fn validate_request(
    stage: &str,
    digest: &str,
    policy: &str,
    json: &str,
    fence: &Fence<'_>,
) -> Result<StageRequest<Value>> {
    let mut request: StageRequest<Value> = serde_json::from_str(json)?;
    check_schema(request.schema_version)?;
    request.inputs.sort_unstable();
    let (actual_digest, actual_policy) = request.checked_digests(fence)?;
    if actual_digest != digest || request.stage != stage || actual_policy != policy {
        bail!("scientific request catalog failed identity verification");
    }
    Ok(request)
}

fn check_schema(version: u32) -> Result<()> {
    anyhow::ensure!(version == 1, "unsupported scientific request schema");
    Ok(())
}

pub(super) struct SealedRequest {
    pub(super) digest: String,
    stage: String,
    policy: String,
    json: String,
}

impl SealedRequest {
    pub(super) fn prepare<P: Serialize>(
        request: &StageRequest<P>,
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        check_schema(request.schema_version)?;
        let (digest, policy, json) = request.encode_for_catalog(maximum, fence)?;
        Ok(Self {
            digest,
            policy,
            json,
            stage: request.stage.clone(),
        })
    }
}

impl Database {
    pub(super) fn store_scientific_request(&self, request: &SealedRequest) -> Result<()> {
        let SealedRequest {
            digest,
            stage,
            policy,
            json,
        } = request;
        self.write(|conn| {
            conn.execute("INSERT INTO scientific_requests(project_id,request_sha256,stage,policy_sha256,request_json)
                VALUES (?1,?2,?3,?4,?5) ON CONFLICT DO NOTHING",
                params![self.project_id(),digest,stage,policy,json])?;
            let matches = conn.query_row(
                "SELECT stage,policy_sha256,request_json FROM scientific_requests
                 WHERE project_id=?1 AND request_sha256=?2",
                params![self.project_id(), digest],
                |row| {
                    Ok((self.inspection_str(row, 0)?, self.inspection_str(row, 1)?, self.inspection_str(row, 2)?)
                        == (stage.as_str(), policy.as_str(), json.as_str()))
                },
            )?;
            if !matches {
                bail!("scientific request catalog differs from its content identity");
            }
            Ok(())
        })
    }

    pub fn scientific_request(&self, digest: &str) -> Result<Option<StageRequest<Value>>> {
        let stored = self.read_optional(
            "SELECT stage,policy_sha256,request_json FROM scientific_requests WHERE project_id=?1 AND request_sha256=?2",
            params![self.project_id(),digest], |row| Ok((self.inspection_text(row,0)?,self.inspection_text(row,1)?,self.inspection_text(row,2)?)))?;
        stored
            .map(|(stage, policy, json)| {
                validate_request(&stage, digest, &policy, &json, &self.job_fence())
            })
            .transpose()
    }
}
