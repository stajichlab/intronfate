//! Reading and writing MALIN intron tables.
//!
//! MALIN (Csűrös 2008) takes a table with one row per taxon and one character per intron *site*:
//!
//! ```text
//! #ORGANISM Hsap  Homo sapiens
//! Hsap    003000030...            0 no intron · ? not observable · 3 / 1 / 2 intron of phase 0 / 1 / 2
//! #MAP    site    kog     alipos  # one line per site
//! #MAP    0       KOG0004 1427
//! ```
//!
//! `alipos` is a nucleotide position in the protein alignment `kog`: `3k` lies between codons `k` and
//! `k+1`, and `3k+1`, `3k+2` lie inside codon `k+1`. That is exactly this project's
//! `(column, phase) = (alipos / 3, alipos % 3)`, so a MALIN site and a [`Site`] are the same thing and
//! conversion is exact in both directions. The phase digit repeats `alipos % 3` (the MALIN guide calls a
//! codon-boundary intron "phase 3"). The guide also allows plain `0/1` tables (the Rogozin format) with `#MAP` lines, where `1`, `2` and
//! `3` all just mean "present": a table that uses only `0`, `1` and `?` takes the phase from `alipos`. A table that uses `2` or `3`
//! has phase-coded digits, and one whose digit contradicts its position is rejected.
//!
//! Tables without `#MAP` lines (for example MALIN's `rogozin_introns_table`) hold `0/1` only: they carry
//! no phase and no alignment, so they import as one matrix with [`PhaseMode::Ignore`] and the site
//! index as its column. Such a matrix cannot be exported again, because its phase is unknown.

use std::collections::BTreeMap;

use crate::error::{Error, Result};
use crate::matrix::{Bitset, Cell, Site, SiteMatrix};
use crate::project::PhaseMode;

/// MALIN character for a present intron of the given phase.
fn present_code(phase: u8) -> char {
    match phase {
        0 => '3',
        1 => '1',
        _ => '2',
    }
}

/// Phase encoded by a MALIN presence digit.
fn phase_of_code(c: char) -> Option<u8> {
    match c {
        '3' => Some(0),
        '1' => Some(1),
        '2' => Some(2),
        _ => None,
    }
}

/// Tip names of a Newick string in leaf order: a token right after `(` or `,` (whitespace skipped), up to `,():;` or whitespace.
/// Quoted labels are not supported.
fn newick_tip_spans(newick: &str) -> Vec<(usize, usize)> {
    let b = newick.as_bytes();
    let mut spans = Vec::new();
    let mut i = 0;
    let mut after_open = false;
    while i < b.len() {
        let c = b[i];
        if c == b'(' || c == b',' {
            after_open = true;
            i += 1;
        } else if c.is_ascii_whitespace() {
            i += 1;
        } else if after_open && !b",():;".contains(&c) {
            let st = i;
            while i < b.len() && !b",():;".contains(&b[i]) && !b[i].is_ascii_whitespace() {
                i += 1;
            }
            spans.push((st, i));
            after_open = false;
        } else {
            after_open = false;
            i += 1;
        }
    }
    spans
}

/// New table, new tree and (new name, old name) pairs from [`cli_safe_names`].
pub type CliSafe = (String, String, Vec<(String, String)>);

/// Rename taxa so that MALIN's command-line programs pair table rows with the right tips.
///
/// Those programs sort the table's taxon names alphabetically and give the i-th to the i-th tip in Newick order, ignoring names
/// (`bench/C2_malin_cli_order`). Every taxon becomes `t01-<name>`, numbered in leaf order (zero-padded to the width of the count),
/// so alphabetical order is leaf order. `-` and not `_` separates, since MALIN's Newick reader turns `_` into a space.
/// Returns the new table, the new tree, and (new name, old name) pairs in leaf order. Errors if rows and tips differ or a tip repeats.
pub fn cli_safe_names(table: &str, tree: &str) -> Result<CliSafe> {
    let spans = newick_tip_spans(tree);
    let tips: Vec<&str> = spans.iter().map(|&(a, b)| &tree[a..b]).collect();
    let rows: Vec<&str> = table
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .filter_map(|l| l.split_whitespace().next())
        .collect();
    let (mut r, mut t) = (rows.clone(), tips.clone());
    r.sort_unstable();
    t.sort_unstable();
    if r != t {
        return Err(Error::parse(format!(
            "table rows and tree tips differ: only in table {:?}, only in tree {:?}",
            rows.iter()
                .filter(|x| !tips.contains(x))
                .collect::<Vec<_>>(),
            tips.iter()
                .filter(|x| !rows.contains(x))
                .collect::<Vec<_>>()
        )));
    }
    if t.windows(2).any(|w| w[0] == w[1]) {
        return Err(Error::parse("duplicate tip names in the tree"));
    }
    let width = tips.len().to_string().len().max(2);
    let map: Vec<(String, String)> = tips
        .iter()
        .enumerate()
        .map(|(i, old)| (format!("t{:0width$}-{old}", i + 1), (*old).to_string()))
        .collect();
    let new_of = |old: &str| {
        map.iter()
            .find(|(_, o)| o == old)
            .map(|(n, _)| n.clone())
            .unwrap()
    };
    let mut tree2 = String::new();
    let mut last = 0;
    for (&(a, b), (new, _)) in spans.iter().zip(&map) {
        tree2.push_str(&tree[last..a]);
        tree2.push_str(new);
        last = b;
    }
    tree2.push_str(&tree[last..]);
    let mut out = String::new();
    for line in table.lines() {
        if line.starts_with("#ORGANISM") {
            let mut it = line.splitn(3, char::is_whitespace);
            let (head, name) = (it.next().unwrap(), it.next().unwrap_or(""));
            out.push_str(&format!("{head} {}", new_of(name)));
            if let Some(rest) = it.next() {
                out.push(' ');
                out.push_str(rest);
            }
        } else if !line.trim().is_empty() && !line.starts_with('#') {
            let (name, states) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
            out.push_str(&format!("{}\t{}", new_of(name), states.trim_start()));
        } else {
            out.push_str(line);
        }
        out.push('\n');
    }
    Ok((out, tree2, map))
}

/// Write matrices (all over the same taxa, in the same order) as one MALIN table with `#MAP` lines.
///
/// Errors when the matrices disagree about their taxa, or when one lacks phase information
/// ([`PhaseMode::Ignore`]), since MALIN positions are `3 * column + phase`.
pub fn to_malin(matrices: &[&SiteMatrix]) -> Result<String> {
    let first = matrices
        .first()
        .ok_or_else(|| Error::parse("no matrix to export"))?;
    let mut seen_names = std::collections::HashSet::new();
    for m in matrices {
        if !seen_names.insert(m.alignment.replace(char::is_whitespace, "_")) {
            return Err(Error::parse(format!(
                "two matrices are both named {:?}; a MALIN `#MAP` identifies sites by alignment name, so \
                 re-importing would merge them",
                m.alignment
            )));
        }
        if m.taxa != first.taxa {
            return Err(Error::parse(format!(
                "alignments {:?} and {:?} have different taxa; a MALIN table needs one shared taxon list",
                first.alignment, m.alignment
            )));
        }
        if matches!(m.phase_mode, PhaseMode::Ignore) {
            return Err(Error::parse(format!(
                "alignment {:?} was built with --ignore-phase, so its sites have no phase and cannot be \
                 written as MALIN positions",
                m.alignment
            )));
        }
    }
    if matrices.iter().all(|m| m.sites.is_empty()) {
        return Err(Error::parse(
            "no sites to export: a MALIN table needs at least one intron site",
        ));
    }
    let mut rows: Vec<String> = vec![String::new(); first.taxa.len()];
    let mut map = String::new();
    let mut site_no = 0usize;
    for m in matrices {
        for site in &m.sites {
            for (t, row) in rows.iter_mut().enumerate() {
                row.push(match site.cell(t) {
                    Cell::Present => present_code(site.phase),
                    Cell::Absent => '0',
                    Cell::Missing => '?',
                });
            }
            let alipos = site
                .col
                .checked_mul(3)
                .and_then(|v| v.checked_add(u32::from(site.phase)))
                .ok_or_else(|| {
                    Error::parse(format!(
                        "column {} of {:?} is too large to express as a MALIN position",
                        site.col, m.alignment
                    ))
                })?;
            map.push_str(&format!(
                "#MAP\t{site_no}\t{}\t{alipos}\n",
                m.alignment.replace(char::is_whitespace, "_"),
            ));
            site_no += 1;
        }
    }
    let mut out = String::new();
    for name in &first.taxa {
        out.push_str(&format!("#ORGANISM {name}\t{name}\n"));
    }
    for (name, row) in first.taxa.iter().zip(&rows) {
        out.push_str(&format!("{name}\t{row}\n"));
    }
    out.push_str(
        "#MAP\tsite\tkog\talipos\t# intron site (0-based) -> alignment, nucleotide position\n",
    );
    out.push_str(&map);
    Ok(out)
}

/// Parse a MALIN table into one matrix per alignment (or a single binary matrix without `#MAP`).
///
/// `fallback_name` names the matrix of a table that has no `#MAP` block.
pub fn from_malin(text: &str, fallback_name: &str) -> Result<Vec<SiteMatrix>> {
    let mut taxa: Vec<String> = Vec::new();
    let mut rows: Vec<Vec<char>> = Vec::new();
    let mut map: BTreeMap<usize, (String, u32)> = BTreeMap::new();
    for (ln, line) in text.lines().enumerate() {
        let line = line.trim_end();
        if let Some(rest) = line.strip_prefix("#MAP") {
            let f: Vec<&str> = rest.split_whitespace().collect();
            if let (Some(site), Some(aln), Some(pos)) = (
                f.first().and_then(|s| s.parse::<usize>().ok()),
                f.get(1),
                f.get(2).and_then(|s| s.parse::<u32>().ok()),
            ) {
                map.insert(site, (aln.to_string(), pos));
            }
            continue;
        }
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let mut parts = line.split_whitespace();
        let (Some(name), Some(chars)) = (parts.next(), parts.next()) else {
            return Err(Error::parse(format!(
                "line {}: expected `<taxon> <characters>`",
                ln + 1
            )));
        };
        taxa.push(name.to_string());
        rows.push(chars.chars().collect());
    }
    if taxa.is_empty() {
        return Err(Error::parse("MALIN table has no taxon rows"));
    }
    if let Some(dup) = taxa
        .iter()
        .enumerate()
        .find(|(i, t)| taxa[..*i].contains(t))
        .map(|(_, t)| t)
    {
        return Err(Error::parse(format!(
            "taxon {dup:?} appears twice in the MALIN table"
        )));
    }
    let n_sites = rows[0].len();
    if rows.iter().any(|r| r.len() != n_sites) {
        return Err(Error::parse("MALIN table rows differ in length"));
    }
    if let Some(bad) = rows.iter().flatten().find(|c| !"0123?".contains(**c)) {
        return Err(Error::parse(format!(
            "unexpected character {bad:?} in MALIN table"
        )));
    }

    let cells_at = |site: usize| -> (Bitset, Bitset) {
        let mut presence = Bitset::new(taxa.len());
        let mut observable = Bitset::new(taxa.len());
        for (t, row) in rows.iter().enumerate() {
            match row[site] {
                '?' => {}
                '0' => {
                    observable.set(t);
                }
                _ => {
                    presence.set(t);
                    observable.set(t);
                }
            }
        }
        (presence, observable)
    };

    if map.is_empty() {
        if rows.iter().flatten().any(|c| *c == '2' || *c == '3') {
            return Err(Error::parse(
                "table contains phase codes 2/3 but no #MAP lines, so intron positions cannot be recovered",
            ));
        }
        let mut sites = Vec::new();
        for s in 0..n_sites {
            let (presence, observable) = cells_at(s);
            if presence.count_ones() > 0 {
                sites.push(Site {
                    col: s as u32,
                    phase: 0,
                    presence,
                    observable,
                });
            }
        }
        return Ok(vec![SiteMatrix::from_parts(
            fallback_name,
            taxa,
            sites,
            PhaseMode::Ignore,
        )]);
    }

    if let Some(missing) = (0..n_sites).find(|s| !map.contains_key(s)) {
        return Err(Error::parse(format!(
            "site {missing} has no #MAP line ({} sites, {} #MAP lines)",
            n_sites,
            map.len()
        )));
    }
    // `1` is a phase code only when the table also uses `2` or `3`; otherwise it is the plain "present" of the 0/1 format (MALIN treats
    // 1, 2 and 3 as identical), and the phase comes from alipos.
    let phase_coded = rows.iter().flatten().any(|c| *c == '2' || *c == '3');
    let mut per_aln: BTreeMap<String, Vec<Site>> = BTreeMap::new();
    for s in 0..n_sites {
        let (aln, alipos) = &map[&s];
        let (col, phase) = (alipos / 3, (alipos % 3) as u8);
        if let Some(c) = rows
            .iter()
            .map(|r| r[s])
            .find(|c| phase_coded && phase_of_code(*c).is_some_and(|p| p != phase))
        {
            return Err(Error::parse(format!(
                "site {s}: code {c} means phase {} but alipos {alipos} implies phase {phase}",
                phase_of_code(c).unwrap_or(0)
            )));
        }
        let (presence, observable) = cells_at(s);
        per_aln.entry(aln.clone()).or_default().push(Site {
            col,
            phase,
            presence,
            observable,
        });
    }
    Ok(per_aln
        .into_iter()
        .map(|(aln, mut sites)| {
            sites.sort_by_key(|s| (s.col, s.phase));
            sites.dedup_by(|dup, keep| {
                let same = (dup.col, dup.phase) == (keep.col, keep.phase);
                if same {
                    keep.presence.or_assign(&dup.presence);
                    keep.observable.or_assign(&dup.observable);
                }
                same
            });
            SiteMatrix::from_parts(&aln, taxa.clone(), sites, PhaseMode::Strict)
        })
        .collect())
}

/// One branch of a MALIN `.rates` file: the probabilities MALIN estimated for the branch above the node, in file order.
#[derive(Clone, Debug, PartialEq)]
pub struct MalinNodeRates {
    /// Node name from the `NodeWithRates[$<id>_<name> ...]` comment (the tip name, or the internal label).
    pub name: String,
    /// P(absent -> present) along the branch.
    pub p_gain: f64,
    /// P(present -> absent) along the branch.
    pub p_loss: f64,
}

/// One rate class of a MALIN `.rates` file (`|class` line): its probability, the root presence probability and the loss and gain
/// rate multipliers relative to the branch probabilities above (1.0 = as given there).
#[derive(Clone, Debug, PartialEq)]
pub struct MalinRateClass {
    pub id: usize,
    pub loss_level: usize,
    pub gain_level: usize,
    pub prob: f64,
    pub root: f64,
    pub loss_mult: f64,
    pub gain_mult: f64,
}

/// A MALIN `.rates` file (the output of `calculateConstantRates` / `calculateRASRates`): the tree, per-branch probabilities and
/// the rate classes. Used to compare MALIN's estimates with this tool's likelihood fit.
#[derive(Clone, Debug, PartialEq)]
pub struct MalinRates {
    /// The `#tree` line (Newick, with MALIN's fitted branch lengths and internal names).
    pub tree: String,
    pub nodes: Vec<MalinNodeRates>,
    pub classes: Vec<MalinRateClass>,
}

impl MalinRates {
    /// The rate levels as `(probability, multiplier)` lists for the gain and the loss dimension, the reference level (multiplier 1) first.
    /// A dimension with one level is returned empty (no rate variation in it). The classes must be the product of the levels: the class
    /// probability is the loss level's times the gain level's, and a level has one multiplier. The branch probabilities of the node
    /// lines refer to the reference levels.
    #[allow(clippy::type_complexity)]
    pub fn levels(&self) -> Result<(Vec<(f64, f64)>, Vec<(f64, f64)>)> {
        if self.classes.is_empty() {
            return Err(Error::parse("the .rates file has no |class lines"));
        }
        let nl = self.classes.iter().map(|c| c.loss_level).max().unwrap() + 1;
        let ng = self.classes.iter().map(|c| c.gain_level).max().unwrap() + 1;
        let mut loss = vec![(0.0, f64::NAN); nl];
        let mut gain = vec![(0.0, f64::NAN); ng];
        for c in &self.classes {
            loss[c.loss_level].0 += c.prob;
            gain[c.gain_level].0 += c.prob;
            for (lv, m, what) in [
                (&mut loss[c.loss_level], c.loss_mult, "loss"),
                (&mut gain[c.gain_level], c.gain_mult, "gain"),
            ] {
                if lv.1.is_nan() {
                    lv.1 = m;
                } else if (lv.1 - m).abs() > 1e-9 * m.abs().max(1.0) {
                    return Err(Error::parse(format!(
                        "a {what} level has two different multipliers ({} and {m})",
                        lv.1
                    )));
                }
            }
        }
        for c in &self.classes {
            let want = loss[c.loss_level].0 * gain[c.gain_level].0;
            if (c.prob - want).abs() > 1e-6 {
                return Err(Error::parse(format!(
                    "class {} has probability {} but its levels multiply to {want}: the classes are not a product of a loss and a gain level",
                    c.id, c.prob
                )));
            }
        }
        let order = |mut v: Vec<(f64, f64)>| -> Result<Vec<(f64, f64)>> {
            if v.len() == 1 {
                return Ok(Vec::new());
            }
            let r = v.iter().position(|l| (l.1 - 1.0).abs() < 1e-9).ok_or_else(|| {
                Error::parse("no level has multiplier 1 (the reference level the node probabilities refer to)")
            })?;
            v.swap(0, r);
            Ok(v)
        };
        Ok((order(gain)?, order(loss)?))
    }
}

/// Parse a MALIN `.rates` file. Only the `#tree` line, the per-node `p(gain) p(loss) // ...NodeWithRates[$i_name ...]` lines and the
/// `|class` lines are read; the other `#`-comment lines (including the per-leaf listings of rate-variation runs) are skipped.
pub fn parse_rates(text: &str) -> Result<MalinRates> {
    let (mut tree, mut nodes, mut classes) = (None, Vec::new(), Vec::new());
    let num = |s: &str, what: &str, n: usize| -> Result<f64> {
        s.trim()
            .parse::<f64>()
            .map_err(|_| Error::parse(format!("line {n}: {what} {s:?} is not a number")))
    };
    for (i, line) in text.lines().enumerate() {
        let n = i + 1;
        if let Some(t) = line.strip_prefix("#tree ") {
            tree = Some(t.trim().to_string());
        } else if let Some(rest) = line.strip_prefix("|class\t") {
            let f: Vec<&str> = rest.split('\t').collect();
            if f.len() < 7 {
                return Err(Error::parse(format!(
                    "line {n}: a |class line needs 7 fields, found {}",
                    f.len()
                )));
            }
            let idx = |s: &str, what: &str| {
                s.trim()
                    .parse::<usize>()
                    .map_err(|_| Error::parse(format!("line {n}: {what} {s:?} is not an integer")))
            };
            classes.push(MalinRateClass {
                id: idx(f[0], "class id")?,
                loss_level: idx(f[1], "loss level")?,
                gain_level: idx(f[2], "gain level")?,
                prob: num(f[3], "class probability", n)?,
                root: num(f[4], "root probability", n)?,
                loss_mult: num(f[5], "loss multiplier", n)?,
                gain_mult: num(f[6], "gain multiplier", n)?,
            });
        } else if !line.starts_with('#')
            && !line.starts_with('|')
            && line.contains("NodeWithRates[$")
        {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 3 {
                return Err(Error::parse(format!(
                    "line {n}: a node line needs p(gain), p(loss) and a comment"
                )));
            }
            let after = &line[line.find("NodeWithRates[$").unwrap() + "NodeWithRates[$".len()..];
            let name = after
                .split_whitespace()
                .next()
                .and_then(|w| w.split_once('_'))
                .map(|(_, name)| name.to_string())
                .ok_or_else(|| {
                    Error::parse(format!(
                        "line {n}: cannot read the node name from {after:?}"
                    ))
                })?;
            nodes.push(MalinNodeRates {
                name,
                p_gain: num(f[0], "p(gain)", n)?,
                p_loss: num(f[1], "p(loss)", n)?,
            });
        }
    }
    let tree = tree.ok_or_else(|| Error::parse("no #tree line"))?;
    if nodes.is_empty() {
        return Err(Error::parse(
            "no node lines (p(gain) p(loss) // NodeWithRates[...])",
        ));
    }
    Ok(MalinRates {
        tree,
        nodes,
        classes,
    })
}

#[cfg(test)]
mod tests {
    use super::cli_safe_names;

    const SAFE_TREE: &str = "(Spunctatus:0.1,(Mmucedo,(B,A)n1:0.2)n2)n3;";
    const SAFE_TABLE: &str = "#ORGANISM A Alpha\n#ORGANISM B B\n#ORGANISM Mmucedo M\n#ORGANISM Spunctatus S\nA\t1100\nB\t0110\nMmucedo\t0010\nSpunctatus\t0001\n#MAP x 1 4\n";

    #[test]
    fn cli_safe_names_number_taxa_in_leaf_order_and_keep_the_rest() {
        let (t, tr, map) = cli_safe_names(SAFE_TABLE, SAFE_TREE).unwrap();
        assert_eq!(
            tr,
            "(t01-Spunctatus:0.1,(t02-Mmucedo,(t03-B,t04-A)n1:0.2)n2)n3;"
        );
        assert!(t.contains("#ORGANISM t04-A Alpha"), "{t}");
        assert!(
            t.contains("t04-A\t1100\n") && t.contains("#MAP x 1 4"),
            "{t}"
        );
        let names: Vec<&str> = map.iter().map(|(n, _)| n.as_str()).collect();
        let mut sorted = names.clone();
        sorted.sort_unstable();
        assert_eq!(names, sorted, "alphabetical order must be leaf order");
        assert_eq!(map[3], ("t04-A".to_string(), "A".to_string()));
    }

    #[test]
    fn cli_safe_names_stop_on_mismatched_taxa_and_use_two_digits_for_twelve() {
        assert!(cli_safe_names(&format!("{SAFE_TABLE}Extra\t1111\n"), SAFE_TREE).is_err());
        let tree = format!(
            "({});",
            (0..12)
                .map(|i| format!("x{i}"))
                .collect::<Vec<_>>()
                .join(",")
        );
        let table: String = (0..12).map(|i| format!("x{i}\t1\n")).collect();
        let (_, _, map) = cli_safe_names(&table, &tree).unwrap();
        assert_eq!(map[9].0, "t10-x9");
        assert_eq!(map[0].0, "t01-x0");
    }

    #[test]
    fn cli_safe_names_read_space_separated_rows() {
        let (t, _, _) = cli_safe_names("Ag 0101\nDm 0011\n", "(Dm,Ag)r;").unwrap();
        assert!(
            t.contains("t01-Dm\t0011") && t.contains("t02-Ag\t0101"),
            "{t}"
        );
    }

    use super::*;

    const TABLE: &str = "#ORGANISM A\tAlpha\n#ORGANISM B\tBeta\nA\t31?\nB\t302\n\
#MAP\tsite\tkog\talipos\t# header\n#MAP\t0\tK1\t3\n#MAP\t1\tK1\t7\n#MAP\t2\tK2\t8\n";

    #[test]
    fn import_maps_alipos_to_column_and_phase() {
        let ms = from_malin(TABLE, "x").unwrap();
        assert_eq!(ms.len(), 2);
        let k1 = &ms[0];
        assert_eq!(k1.alignment, "K1");
        assert_eq!(
            k1.sites
                .iter()
                .map(|s| (s.col, s.phase))
                .collect::<Vec<_>>(),
            vec![(1, 0), (2, 1)]
        );
        assert_eq!(k1.pattern(0), "11");
        assert_eq!(k1.pattern(1), "10");
        let k2 = &ms[1];
        assert_eq!((k2.sites[0].col, k2.sites[0].phase), (2, 2));
        assert_eq!(k2.pattern(0), "?1", "A is `?` at that site");
    }

    #[test]
    fn export_then_import_is_lossless() {
        let ms = from_malin(TABLE, "x").unwrap();
        let refs: Vec<&SiteMatrix> = ms.iter().collect();
        let text = to_malin(&refs).unwrap();
        assert!(text.contains("A\t31?"), "{text}");
        assert!(text.contains("B\t302"), "{text}");
        let back = from_malin(&text, "x").unwrap();
        assert_eq!(back.len(), 2);
        for (a, b) in ms.iter().zip(&back) {
            assert_eq!(a.alignment, b.alignment);
            assert_eq!(a.sites.len(), b.sites.len());
            for i in 0..a.sites.len() {
                assert_eq!(
                    (a.sites[i].col, a.sites[i].phase),
                    (b.sites[i].col, b.sites[i].phase)
                );
                assert_eq!(a.pattern(i), b.pattern(i));
            }
        }
    }

    #[test]
    fn a_phase_code_that_contradicts_alipos_is_rejected() {
        // phase-coded table (it uses a 2): the 2 at a codon-boundary position (phase 0) contradicts alipos
        let bad = "A\t21\nB\t00\n#MAP\t0\tK\t3\n#MAP\t1\tK\t7\n";
        let err = from_malin(bad, "x").unwrap_err().to_string();
        assert!(err.contains("implies phase"), "{err}");
    }

    #[test]
    fn a_plain_zero_one_table_with_map_lines_takes_the_phase_from_alipos() {
        // the MALIN guide: 1, 2 and 3 all mean present; a 0/1 table with #MAP lines is valid and `1` is not a phase code
        let ms = from_malin(
            "A\t110\nB\t001\n#MAP\t0\tK\t3\n#MAP\t1\tK\t7\n#MAP\t2\tK\t8\n",
            "x",
        )
        .unwrap();
        assert_eq!(ms.len(), 1);
        let got: Vec<(u32, u8, bool, bool)> = ms[0]
            .sites
            .iter()
            .map(|s| (s.col, s.phase, s.presence.test(0), s.presence.test(1)))
            .collect();
        assert_eq!(
            got,
            vec![
                (1, 0, true, false),
                (2, 1, true, false),
                (2, 2, false, true)
            ]
        );
        assert_eq!(ms[0].phase_mode, PhaseMode::Strict);
        // exported back, the phase codes are written (3 / 1 / 2)
        let out = to_malin(&[&ms[0]]).unwrap();
        assert!(out.contains("A\t310") && out.contains("B\t002"), "{out}");
    }

    #[test]
    fn binary_table_imports_without_phase_and_cannot_be_exported() {
        let ms = from_malin("A\t0110\nB\t0001\n", "bin").unwrap();
        assert_eq!(ms.len(), 1);
        assert_eq!(ms[0].phase_mode, PhaseMode::Ignore);
        assert_eq!(
            ms[0].sites.iter().map(|s| s.col).collect::<Vec<_>>(),
            vec![1, 2, 3]
        );
        assert!(to_malin(&[&ms[0]]).is_err());
    }

    #[test]
    fn phase_codes_without_a_map_are_refused() {
        assert!(from_malin("A\t3\nB\t0\n", "x").is_err());
    }

    #[test]
    fn malformed_tables_error_instead_of_panicking() {
        assert!(from_malin("", "x").is_err());
        assert!(from_malin("A\t01\nB\t0\n", "x").is_err(), "ragged rows");
        assert!(from_malin("A\t0x\nB\t00\n", "x").is_err(), "bad character");
        assert!(
            from_malin("A\t00\nB\t00\n#MAP\t0\tK\t3\n", "x").is_err(),
            "site 1 unmapped"
        );
    }

    #[test]
    fn parse_rates_reads_tree_nodes_and_classes() {
        // synthetic file in the layout of MALIN's output (not MALIN data)
        let text = "#| Arguments: table tree\n#tree ((A:0.1, B:0.2) AB:0.3, C:0.4) Root:1.0;\n# p(gain)\tp(loss)\t// node info\n\
0.01\t0.30\t// x.NodeWithRates[$0_A len 0.1 prnt $3_AB chld []; gain 0.1]\n\
0.02\t0.40\t// x.NodeWithRates[$1_B len 0.2 prnt $3_AB chld []; gain 0.1]\n\
0.03\t0.50\t// x.NodeWithRates[$3_AB len 0.3 prnt $5_Root chld [$0_A, $1_B]; gain 0.1]\n\
#class\tid\tlosslevel\tgainlevel\tprob\troot\tloss\tgain\n\
|class\t0\t0\t0\t0.25\t0.07\t0.4\t1.0\n|class\t1\t1\t0\t0.75\t0.07\t1.0\t1.0\n";
        let r = parse_rates(text).unwrap();
        assert!(r.tree.starts_with("((A:0.1"));
        assert_eq!(r.nodes.len(), 3);
        assert_eq!(
            (
                r.nodes[2].name.as_str(),
                r.nodes[2].p_gain,
                r.nodes[2].p_loss
            ),
            ("AB", 0.03, 0.5)
        );
        assert_eq!(r.classes.len(), 2);
        assert_eq!(
            (
                r.classes[0].loss_level,
                r.classes[0].gain_level,
                r.classes[0].prob
            ),
            (0, 0, 0.25)
        );
        assert_eq!(
            (
                r.classes[1].root,
                r.classes[1].loss_mult,
                r.classes[1].gain_mult
            ),
            (0.07, 1.0, 1.0)
        );
        assert!(parse_rates("#tree (A,B);\n").is_err()); // no nodes
        assert!(parse_rates("0.1\t0.2\t// NodeWithRates[$0_A len 1]\n").is_err()); // no tree
        assert!(parse_rates("#tree (A,B);\nxx\t0.2\t// NodeWithRates[$0_A len 1]\n").is_err());
        // not a number
    }

    #[test]
    fn levels_come_from_the_classes_with_the_reference_first() {
        let mk = |classes: &str| {
            parse_rates(&format!(
                "#tree (A,B);\n0.1\t0.2\t// x.NodeWithRates[$0_A len 1]\n{classes}"
            ))
            .unwrap()
        };
        // two loss levels, one gain level (MALIN's published structure): the reference (multiplier 1) first
        let r = mk("|class\t0\t0\t0\t0.2\t0.07\t0.4\t1.0\n|class\t1\t1\t0\t0.8\t0.07\t1.0\t1.0\n");
        let (g, l) = r.levels().unwrap();
        assert!(g.is_empty());
        assert_eq!(l, vec![(0.8, 1.0), (0.2, 0.4)]);
        // a 2 x 2 grid whose probabilities multiply
        let r = mk(
            "|class\t0\t0\t0\t0.12\t0.1\t0.5\t2.0\n|class\t1\t0\t1\t0.18\t0.1\t0.5\t1.0\n\
|class\t2\t1\t0\t0.28\t0.1\t1.0\t2.0\n|class\t3\t1\t1\t0.42\t0.1\t1.0\t1.0\n",
        );
        let (g, l) = r.levels().unwrap();
        assert_eq!(g[0], (0.6, 1.0));
        assert!((g[1].0 - 0.4).abs() < 1e-12 && g[1].1 == 2.0);
        assert_eq!(l[0].1, 1.0);
        assert!((l[0].0 - 0.7).abs() < 1e-12 && (l[1].0 - 0.3).abs() < 1e-12);
        // refusals: not a product, two multipliers for one level, no reference level
        assert!(mk("|class\t0\t0\t0\t0.5\t0.1\t0.5\t1.0\n|class\t1\t0\t1\t0.1\t0.1\t0.5\t1.0\n|class\t2\t1\t0\t0.2\t0.1\t1.0\t1.0\n|class\t3\t1\t1\t0.2\t0.1\t1.0\t1.0\n").levels().is_err());
        assert!(
            mk("|class\t0\t0\t0\t0.5\t0.1\t0.5\t1.0\n|class\t1\t0\t1\t0.5\t0.1\t0.6\t1.0\n")
                .levels()
                .is_err()
        );
        assert!(
            mk("|class\t0\t0\t0\t0.5\t0.1\t0.5\t1.0\n|class\t1\t1\t0\t0.5\t0.1\t0.9\t1.0\n")
                .levels()
                .is_err()
        );
        assert!(mk("").levels().is_err());
    }
}
