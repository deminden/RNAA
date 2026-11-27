//! Correlation producer receipts and final manifest writing.
mod producer;
pub(super) use producer::verify_producer_outputs;

#[cfg(test)]
mod tests;
