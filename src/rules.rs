//! Naming rules of the IUPAC Recommendations 2013 kept as data (src/iupac_rules.txt), made into
//! constants by build.rs. Each table names its Blue Book section.

include!(concat!(env!("OUT_DIR"), "/rules.rs"));

#[cfg(test)]
mod tests {
    use super::*;

    /// The tables have the sizes and order the namer counts on.
    #[test]
    fn tables_are_whole() {
        assert_eq!(MULT[2], "di");
        assert_eq!(MULT[30], "triaconta");
        assert_eq!(MULT_COMPLEX[4], "tetrakis");
        assert_eq!(STEMS[1], "meth");
        assert_eq!(STEMS[60], "hexacont");
        assert_eq!(REPLACEMENT_PREFIXES[0], (9, "fluora"));
        assert_eq!(REPLACEMENT_PREFIXES[4], (8, "oxa"));
        assert_eq!(HYDRIDE_SENIORITY[0], 7);
        assert_eq!(CLASS_SENIORITY.len(), 43);
    }
}
