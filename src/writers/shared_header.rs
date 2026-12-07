
/// Creates the `##key=value` preamble shared by the TSV outputs: version, UTC datetime, and command.
/// The lines are joined with `\n` and have no trailing newline, so the caller writes one after it.
pub fn create_generic_header() -> String {
    let mut header_lines: Vec<String> = vec![];

    // add a header for the aardvark version
    let ver: &str = crate::cli::core::FULL_VERSION.as_str(); // clippy gets weird about direct access
    header_lines.push(format!("##aardvark_version={ver}"));

    // add a header for the date and time
    header_lines.push(format!("##datetime={}", chrono::Utc::now().format("%Y-%m-%d %H:%M:%S")));

    // add a header for the command that was run
    header_lines.push(format!("##command={}", std::env::args().collect::<Vec<String>>().join(" ")));

    // now just join it all together
    header_lines.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The header is the version, datetime, and command rows with no trailing newline.
    #[test]
    fn test_generic_header_rows() {
        let header = create_generic_header();
        let lines: Vec<&str> = header.lines().collect();
        assert_eq!(lines.len(), 3);
        assert!(lines[0].starts_with("##aardvark_version="));
        assert!(lines[1].starts_with("##datetime="));
        assert!(lines[2].starts_with("##command="));
        assert!(!header.ends_with('\n'));
    }
}
