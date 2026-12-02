//! SVG figures of intron positions across taxa, drawn from a [`SiteMatrix`] and (optionally) the Dollo placement of gains and
//! losses on the tree. Pure string output, no drawing dependency.
//!
//! Two styles of one gene family (one alignment):
//!
//! * [`Style::Gene`]: x is the **alignment column**, so the rows line up; one tick per intron, coloured by phase. An absent
//!   position is a short hollow tick, an unobserved one (`?`) a grey dot, so "not there" and "can't tell" look different.
//! * [`Style::Matrix`]: sites are equally spaced columns, taxa are rows (the usual presence/absence view).
//!
//! The species tree is drawn on the left as a cladogram. With Dollo results, each branch carries `+g` (origins placed on it) and
//! `−l` (losses on it), summed over the drawn sites, or for the single site chosen with [`PlotOptions::site`].

use std::fmt::Write as _;

use crate::error::{Error, Result};
use crate::matrix::{Cell, SiteMatrix};
use crate::score::{DolloResult, ScoringData};
use crate::tree::NodeId;

/// Which figure to draw.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Style {
    Gene,
    Matrix,
}

impl Style {
    pub fn parse(s: &str) -> Option<Style> {
        match s {
            "gene" => Some(Style::Gene),
            "matrix" => Some(Style::Matrix),
            _ => None,
        }
    }
}

/// What to draw.
#[derive(Clone, Debug)]
pub struct PlotOptions {
    pub style: Style,
    /// Alignment (family) to draw; required for a combined matrix.
    pub family: Option<String>,
    /// Draw only this site (`<column>:<phase>`, or `<alignment>:<column>:<phase>` when combined). The tree then shows that
    /// site's own gain and loss branches.
    pub site: Option<String>,
    /// Title; defaults to the alignment name.
    pub title: Option<String>,
}

impl Default for PlotOptions {
    fn default() -> Self {
        PlotOptions {
            style: Style::Gene,
            family: None,
            site: None,
            title: None,
        }
    }
}

/// Colour-blind safe (Okabe-Ito) colours for phase 0, 1, 2.
const PHASE_COLOURS: [&str; 3] = ["#0072B2", "#E69F00", "#009E73"];
const ROW_H: f64 = 22.0;
const TREE_W: f64 = 150.0;
const TOP: f64 = 64.0;
const PAD: f64 = 16.0;

fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn phase_colour(p: u8) -> &'static str {
    PHASE_COLOURS[(p as usize).min(2)]
}

/// Render the figure as an SVG document.
pub fn render_svg(
    m: &SiteMatrix,
    data: &ScoringData,
    dollo: Option<&DolloResult>,
    opts: &PlotOptions,
) -> Result<String> {
    // ---- which sites
    let mut sites: Vec<usize> = (0..m.sites.len()).collect();
    let mut alen = if m.alen > 0 {
        m.alen as f64
    } else {
        f64::from(m.sites.iter().map(|s| s.col).max().unwrap_or(0) + 1)
    };
    let mut name = m.alignment.clone();
    if m.is_combined() {
        let fam = opts.family.as_deref().ok_or_else(|| {
            Error::parse(
                "this is a combined matrix: choose one alignment with --family (gene and matrix figures are per alignment)",
            )
        })?;
        let fi = m
            .families
            .iter()
            .position(|f| f.name == fam)
            .ok_or_else(|| {
                Error::parse(format!("no alignment named {fam} in the combined matrix"))
            })?;
        sites.retain(|&i| m.site_family[i] as usize == fi);
        name = fam.to_string();
        let last_col = sites.iter().map(|&i| m.site_column(i)).max().unwrap_or(0);
        alen = f64::from(last_col + 1).max(1.0);
    }
    if let Some(label) = &opts.site {
        sites.retain(|&i| &m.site_label(i) == label);
        if sites.is_empty() {
            return Err(Error::parse(format!("no site {label} in the matrix")));
        }
    }
    if sites.is_empty() {
        return Err(Error::parse("no intron positions to draw"));
    }

    // ---- rows: tree tips in order, then matrix taxa the tree lacks
    let mut rows: Vec<(String, Option<usize>)> = data
        .tip_names
        .iter()
        .map(|n| (n.clone(), m.taxa.iter().position(|t| t == n)))
        .collect();
    for (i, t) in m.taxa.iter().enumerate() {
        if !data.tip_names.contains(t) {
            rows.push((t.clone(), Some(i)));
        }
    }
    let label_w = rows
        .iter()
        .map(|(n, _)| n.chars().count())
        .max()
        .unwrap_or(4) as f64
        * 7.0
        + 12.0;

    let (plot_w, col_w) = match opts.style {
        Style::Gene => (900.0, 0.0),
        Style::Matrix => {
            let cw = 16.0;
            ((sites.len() as f64 * cw).max(120.0), cw)
        }
    };
    let x0 = PAD + TREE_W + 40.0 + label_w; // left edge of the plot area
    let width = x0 + plot_w.max(640.0) + PAD + 10.0; // wide enough for the legend
    let height = TOP + rows.len() as f64 * ROW_H + 70.0;
    let row_y = |r: usize| TOP + (r as f64 + 0.5) * ROW_H;
    let site_x = |k: usize, si: usize| match opts.style {
        Style::Gene => x0 + (f64::from(m.site_column(si)) + 0.5) / alen * plot_w,
        Style::Matrix => x0 + (k as f64 + 0.5) * col_w,
    };

    let mut s = String::new();
    let _ = write!(
        s,
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{height:.0}" viewBox="0 0 {width:.0} {height:.0}" font-family="Helvetica, Arial, sans-serif" font-size="11">
<rect width="100%" height="100%" fill="#ffffff"/>
"##
    );
    let title = opts.title.clone().unwrap_or_else(|| name.clone());
    let _ = writeln!(
        s,
        r##"<text x="{PAD}" y="22" font-size="15" font-weight="bold" fill="#222">{}</text>"##,
        esc(&title)
    );
    let sub = match opts.style {
        Style::Gene => format!(
            "{} intron positions, x = alignment column (1-{})",
            sites.len(),
            alen as u32
        ),
        Style::Matrix => format!(
            "{} intron positions, one column each, ordered by alignment column",
            sites.len()
        ),
    };
    let _ = writeln!(
        s,
        r##"<text x="{PAD}" y="38" fill="#555">{}</text>"##,
        esc(&sub)
    );

    // ---- tree
    let tree = &data.tree;
    let row_of_tip: std::collections::HashMap<NodeId, usize> =
        data.tips.iter().enumerate().map(|(r, &t)| (t, r)).collect();
    let mut height_of = vec![0usize; tree.len()];
    let mut y_of = vec![0.0f64; tree.len()];
    for &v in tree.postorder() {
        let ch = tree.children(v);
        if ch.is_empty() {
            y_of[v] = row_y(*row_of_tip.get(&v).unwrap_or(&0));
        } else {
            height_of[v] = ch.iter().map(|&c| height_of[c]).max().unwrap_or(0) + 1;
            y_of[v] = ch.iter().map(|&c| y_of[c]).sum::<f64>() / ch.len() as f64;
        }
    }
    let hmax = height_of[tree.root()].max(1) as f64;
    let x_of = |v: NodeId| PAD + TREE_W * (1.0 - height_of[v] as f64 / hmax);

    // per-branch gain/loss marks
    let mut gains = vec![0u64; tree.len()];
    let mut losses = vec![0u64; tree.len()];
    if let Some(d) = dollo {
        let shown: std::collections::HashSet<String> =
            sites.iter().map(|&i| m.site_label(i)).collect();
        for ds in d.sites.iter().filter(|ds| shown.contains(&ds.label)) {
            if let Some(g) = ds.gain_id {
                gains[g] += 1;
            }
            for &l in &ds.loss_ids {
                losses[l] += 1;
            }
        }
    }

    s.push_str(r##"<g stroke="#444" stroke-width="1.2" fill="none">"##);
    for &v in tree.postorder() {
        if v == tree.root() {
            continue;
        }
        let p = tree.parent(v).unwrap_or(tree.root());
        let _ = write!(
            s,
            r#"<path d="M{:.1} {:.1}V{:.1}H{:.1}"/>"#,
            x_of(p),
            y_of[p],
            y_of[v],
            x_of(v)
        );
    }
    s.push_str("</g>\n");
    if dollo.is_some() {
        for v in 0..tree.len() {
            let (g, l) = (gains[v], losses[v]);
            if g == 0 && l == 0 {
                continue;
            }
            let (xa, xb) = if v == tree.root() {
                (x_of(v) - 4.0, x_of(v) + 20.0)
            } else {
                (x_of(tree.parent(v).unwrap_or(tree.root())), x_of(v))
            };
            // A short branch cannot hold both labels side by side under each other's neighbours: put the gain at its start and the loss
            // at its end, so the loss of one row and the gain of the row below it do not meet.
            let narrow = v != tree.root() && xb - xa < 70.0;
            let (xg, ag, xl, al) = if narrow {
                (xa + 3.0, "start", xb - 3.0, "end")
            } else {
                let c = (xa + xb) / 2.0;
                (c, "middle", c, "middle")
            };
            // Gains above the branch, losses below it: each stays inside the row's own band (a stack of two above the line
            // reached into the row above and read as that branch's label).
            let y = y_of[v] - 3.0;
            if g > 0 {
                let _ = write!(
                    s,
                    r##"<text x="{xg:.1}" y="{y:.1}" text-anchor="{ag}" font-size="10" fill="#0a7d2c" font-weight="bold" stroke="#fff" stroke-width="3" paint-order="stroke">+{g}</text>"##
                );
            }
            if l > 0 {
                let y = y_of[v] + 11.0;
                let _ = write!(
                    s,
                    r##"<text x="{xl:.1}" y="{y:.1}" text-anchor="{al}" font-size="10" fill="#c0392b" font-weight="bold" stroke="#fff" stroke-width="3" paint-order="stroke">&#8722;{l}</text>"##
                );
            }
        }
    }

    // ---- rows
    let lx = PAD + TREE_W + 8.0;
    for (r, (tname, mi)) in rows.iter().enumerate() {
        let y = row_y(r);
        let unannotated = mi.is_none_or(|i| !m.annotated[i]);
        let fill = if unannotated { "#999" } else { "#222" };
        let note = if unannotated { " (no annotation)" } else { "" };
        let _ = writeln!(
            s,
            r##"<text x="{lx:.1}" y="{:.1}" fill="{fill}" font-style="{}">{}{}</text>"##,
            y + 4.0,
            if unannotated { "italic" } else { "normal" },
            esc(tname),
            note
        );
        // leader line from label to plot area
        let _ = writeln!(
            s,
            r##"<line x1="{:.1}" y1="{y:.1}" x2="{:.1}" y2="{y:.1}" stroke="#ddd" stroke-dasharray="1 3"/>"##,
            lx + tname.chars().count() as f64 * 7.0 + 4.0 + if unannotated { 105.0 } else { 0.0 },
            x0
        );
        if matches!(opts.style, Style::Gene) {
            let _ = writeln!(
                s,
                r##"<line x1="{x0:.1}" y1="{y:.1}" x2="{:.1}" y2="{y:.1}" stroke="{}" stroke-width="2.5"/>"##,
                x0 + plot_w,
                if unannotated { "#e5e5e5" } else { "#b8b8b8" }
            );
        }
        let Some(ti) = *mi else { continue };
        for (k, &si) in sites.iter().enumerate() {
            let x = site_x(k, si);
            let ph = m.sites[si].phase;
            match (m.sites[si].cell(ti), opts.style) {
                (Cell::Present, Style::Gene) => {
                    let _ = write!(
                        s,
                        r##"<line x1="{x:.1}" y1="{:.1}" x2="{x:.1}" y2="{:.1}" stroke="{}" stroke-width="2"/><circle cx="{x:.1}" cy="{:.1}" r="3" fill="{}"/>"##,
                        y - 7.0,
                        y + 7.0,
                        phase_colour(ph),
                        y - 7.0,
                        phase_colour(ph)
                    );
                }
                (Cell::Present, Style::Matrix) => {
                    let _ = write!(
                        s,
                        r##"<circle cx="{x:.1}" cy="{y:.1}" r="5.5" fill="{}"/>"##,
                        phase_colour(ph)
                    );
                }
                (Cell::Absent, Style::Gene) => {
                    let _ = write!(
                        s,
                        r##"<line x1="{x:.1}" y1="{:.1}" x2="{x:.1}" y2="{:.1}" stroke="{}" stroke-width="1" opacity="0.55"/>"##,
                        y - 3.0,
                        y + 3.0,
                        phase_colour(ph)
                    );
                }
                (Cell::Absent, Style::Matrix) => {
                    let _ = write!(
                        s,
                        r##"<circle cx="{x:.1}" cy="{y:.1}" r="5" fill="#fff" stroke="{}" stroke-width="1" opacity="0.7"/>"##,
                        phase_colour(ph)
                    );
                }
                (Cell::Missing, _) => {
                    let _ = write!(
                        s,
                        r##"<circle cx="{x:.1}" cy="{y:.1}" r="1.8" fill="#aaa"/>"##
                    );
                }
            }
        }
    }

    // ---- site labels (matrix) or column axis (gene)
    let ybot = TOP + rows.len() as f64 * ROW_H + 6.0;
    match opts.style {
        Style::Matrix => {
            if sites.len() <= 60 {
                for (k, &si) in sites.iter().enumerate() {
                    let x = site_x(k, si);
                    let _ = write!(
                        s,
                        r##"<text transform="translate({x:.1} {:.1}) rotate(-60)" font-size="9" fill="#555">{}:{}</text>"##,
                        TOP - 4.0,
                        m.site_column(si),
                        m.sites[si].phase
                    );
                }
            }
        }
        Style::Gene => {
            let _ = writeln!(
                s,
                r##"<line x1="{x0:.1}" y1="{ybot:.1}" x2="{:.1}" y2="{ybot:.1}" stroke="#666"/>"##,
                x0 + plot_w
            );
            let step = nice_step(alen);
            let mut c = 0.0;
            while c <= alen {
                let x = x0 + c / alen * plot_w;
                let _ = write!(
                    s,
                    r##"<line x1="{x:.1}" y1="{ybot:.1}" x2="{x:.1}" y2="{:.1}" stroke="#666"/><text x="{x:.1}" y="{:.1}" text-anchor="middle" fill="#555">{}</text>"##,
                    ybot + 4.0,
                    ybot + 16.0,
                    c as u32
                );
                c += step;
            }
        }
    }

    // ---- legend
    let ly = height - 28.0;
    let mut lxp = x0;
    for p in 0..3u8 {
        let _ = write!(
            s,
            r##"<circle cx="{:.1}" cy="{ly:.1}" r="5" fill="{}"/><text x="{:.1}" y="{:.1}" fill="#333">phase {p}</text>"##,
            lxp + 5.0,
            phase_colour(p),
            lxp + 14.0,
            ly + 4.0
        );
        lxp += 70.0;
    }
    let _ = write!(
        s,
        r##"<circle cx="{:.1}" cy="{ly:.1}" r="5" fill="#fff" stroke="#777"/><text x="{:.1}" y="{:.1}" fill="#333">observed absent</text>"##,
        lxp + 5.0,
        lxp + 14.0,
        ly + 4.0
    );
    lxp += 120.0;
    let _ = write!(
        s,
        r##"<circle cx="{:.1}" cy="{ly:.1}" r="2" fill="#aaa"/><text x="{:.1}" y="{:.1}" fill="#333">not observed</text>"##,
        lxp + 5.0,
        lxp + 14.0,
        ly + 4.0
    );
    if dollo.is_some() {
        lxp += 110.0;
        let _ = write!(
            s,
            r##"<text x="{lxp:.1}" y="{:.1}" fill="#0a7d2c" font-weight="bold">+n</text><text x="{:.1}" y="{:.1}" fill="#333">Dollo origins</text><text x="{:.1}" y="{:.1}" fill="#c0392b" font-weight="bold">&#8722;n</text><text x="{:.1}" y="{:.1}" fill="#333">losses (on branch)</text>"##,
            ly + 4.0,
            lxp + 20.0,
            ly + 4.0,
            lxp + 100.0,
            ly + 4.0,
            lxp + 118.0,
            ly + 4.0
        );
    }
    s.push_str("</svg>\n");
    Ok(s)
}

/// A round tick spacing giving about eight ticks over `len`.
fn nice_step(len: f64) -> f64 {
    let raw = (len / 8.0).max(1.0);
    let mag = 10f64.powf(raw.log10().floor());
    for k in [1.0, 2.0, 5.0, 10.0] {
        if k * mag >= raw {
            return k * mag;
        }
    }
    10.0 * mag
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::{Bitset, Site, SiteMatrix};
    use crate::project::PhaseMode;
    use crate::score;
    use crate::tree::Tree;

    /// Five taxa, three sites: the demo's patterns 11101, 01100, 10011 over (s1,s2,s3,s4,out).
    fn fixture() -> (SiteMatrix, Tree) {
        let pats = [("11101", 4u32, 0u8), ("01100", 6, 0), ("10011", 9, 0)];
        let sites = pats
            .iter()
            .map(|(p, col, ph)| {
                let mut presence = Bitset::new(5);
                let mut observable = Bitset::new(5);
                for (i, c) in p.chars().enumerate() {
                    observable.set(i);
                    if c == '1' {
                        presence.set(i);
                    }
                }
                Site {
                    col: *col,
                    phase: *ph,
                    presence,
                    observable,
                }
            })
            .collect();
        let taxa: Vec<String> = ["species1", "species2", "species3", "species4", "outgroup"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let m = {
            let mut m = SiteMatrix::from_parts("demo", taxa, sites, PhaseMode::Strict);
            m.alen = 15;
            m
        };
        let t = Tree::from_newick("(outgroup,((species1,(species2,species3)),species4));").unwrap();
        (m, t)
    }

    #[test]
    fn gene_figure_has_one_tick_per_intron_and_dollo_marks() {
        let (m, t) = fixture();
        let (data, _) = score::prepare(&m, &t, &["outgroup".into()], 1).unwrap();
        let d = score::score_dollo(&data, false);
        let svg = render_svg(&m, &data, Some(&d), &PlotOptions::default()).unwrap();
        assert!(svg.starts_with("<svg"));
        assert!(svg.trim_end().ends_with("</svg>"));
        // 4 + 2 + 3 = 9 carriers, each drawn as one phase-0 circle (plus 3 legend/phase dots of the same colour)
        let carriers = svg.matches(r##"r="3" fill="#0072B2""##).count();
        assert_eq!(carriers, 9);
        for name in ["species1", "species4", "outgroup"] {
            assert!(svg.contains(name));
        }
        // demo totals: 3 Dollo gains, 2 losses
        let plus: u64 = d.total_gains;
        let minus: u64 = d.total_losses;
        assert_eq!((plus, minus), (3, 2));
        assert!(svg.contains("+2") && svg.contains("&#8722;1"));
    }

    #[test]
    fn matrix_figure_and_single_site() {
        let (m, t) = fixture();
        let (data, _) = score::prepare(&m, &t, &["outgroup".into()], 1).unwrap();
        let d = score::score_dollo(&data, false);
        let o = PlotOptions {
            style: Style::Matrix,
            site: Some("6:0".into()),
            ..Default::default()
        };
        let svg = render_svg(&m, &data, Some(&d), &o).unwrap();
        assert_eq!(svg.matches(r##"r="5.5" fill="#0072B2""##).count(), 2); // site 6:0 is carried by two taxa
        assert!(svg.contains("+1"));
        assert!(!svg.contains("&#8722;1"), "site 6:0 needs no loss");
    }

    #[test]
    fn unknown_site_is_an_error() {
        let (m, t) = fixture();
        let (data, _) = score::prepare(&m, &t, &["outgroup".into()], 1).unwrap();
        let o = PlotOptions {
            site: Some("99:0".into()),
            ..Default::default()
        };
        assert!(render_svg(&m, &data, None, &o).is_err());
    }
}
