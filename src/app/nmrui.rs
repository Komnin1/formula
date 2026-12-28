//! The NMR tab: predicted ¹H and ¹³C spectra of the drawn (or selected) structures, a peak
//! table, the shifts written next to the atoms, and the peak list to copy or paste.

use super::*;
use crate::nmr::{self, Peak, Prediction};
use crate::spectrum::{self, Spectrum};
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::rc::Rc;

/// Prediction for one structure (connected piece) of the drawing.
pub struct NmrResult {
    pub atoms: Vec<usize>,
    pub p: Prediction,
}

/// Solvent name, residual ¹H and ¹³C peaks, and whether OH/NH protons exchange away.
const SOLVENTS: &[(&str, Option<f64>, Option<f64>, bool)] = &[
    ("CDCl₃", Some(7.26), Some(77.16), false),
    ("CD₂Cl₂", Some(5.32), Some(53.84), false),
    ("DMSO-d₆", Some(2.50), Some(39.52), false),
    ("CD₃OD", Some(3.31), Some(49.00), true),
    ("D₂O", Some(4.79), None, true),
    ("C₆D₆", Some(7.16), Some(128.06), false),
    ("Acetone-d₆", Some(2.05), Some(29.84), false),
];

const NMR_BLUE: Color32 = Color32::from_rgb(20, 90, 200);

impl App {
    /// Predictions for the selected structures (or all), recomputed when the drawing changes.
    pub(super) fn nmr_results(&mut self) -> Rc<Vec<NmrResult>> {
        let mut h = DefaultHasher::new();
        self.topology_key().hash(&mut h);
        // Alkene geometry (cis/trans) depends on where atoms are.
        for a in &self.doc.atoms {
            ((a.pos.x / 4.0).round() as i32, (a.pos.y / 4.0).round() as i32).hash(&mut h);
        }
        (self.nmr_solvent, (self.nmr_enrich * 10.0).round() as i64).hash(&mut h);
        let key = h.finish();
        if let Some((k, r)) = &self.nmr_cache {
            if *k == key {
                return r.clone();
            }
        }
        let chosen: HashSet<usize> = self.selected_or_all_atoms().into_iter().collect();
        let mut out = Vec::new();
        for frag in self.doc.fragments() {
            let f: Vec<usize> = frag.into_iter().filter(|i| chosen.contains(i)).collect();
            // Anything with an NMR nucleus counts, carbon-free ones too (PF6⁻, BF4⁻, H2O...).
            let nmr_atom = |i: usize| {
                let a = &self.doc.atoms[i];
                a.label.is_some() || matches!(a.el, 1 | 6 | 9 | 15) || self.doc.implicit_h(i) > 0
            };
            // (A group at an unstated place: several compounds, each with a spectrum of its own.)
            if f.is_empty() || f.len() > 400 || !f.iter().any(|&i| nmr_atom(i)) || f.iter().any(|&i| crate::variable::is_point(&self.doc, i)) {
                continue;
            }
            let o = nmr::Options { exchange: SOLVENTS[self.nmr_solvent].3, solvent: nmr::solvent_class(SOLVENTS[self.nmr_solvent].0), enrich: self.nmr_enrich / 100.0, ..Default::default() };
            let p = nmr::predict_with(&self.doc, &f, o);
            if p.h.is_empty() && p.c.is_empty() && p.f.is_empty() && p.p.is_empty() && p.n.is_empty() {
                continue;
            }
            out.push(NmrResult { atoms: f, p });
            if out.len() >= 6 {
                break;
            }
        }
        let r = Rc::new(out);
        self.nmr_cache = Some((key, r.clone()));
        r
    }

    /// Peaks shown for the current nucleus and solvent.
    fn nmr_peaks<'a>(&self, r: &'a NmrResult) -> Vec<&'a Peak> {
        let exchanges = SOLVENTS[self.nmr_solvent].3;
        match self.nmr_nucleus {
            13 => r.p.c.iter().collect(),
            19 => r.p.f.iter().collect(),
            31 => r.p.p.iter().collect(),
            15 => r.p.n.iter().collect(),
            _ => r.p.h.iter().filter(|p| !(exchanges && p.mult == "br s")).collect(),
        }
    }

    /// The spectrum to draw for the current nucleus, spectrometer and solvent.
    fn nmr_spectrum<'a>(&self, r: &'a NmrResult) -> Spectrum<'a> {
        let s = SOLVENTS[self.nmr_solvent];
        Spectrum { peaks: self.nmr_peaks(r), nucleus: self.nmr_nucleus, mhz: self.nmr_mhz, solvent: s.0, residual: (s.1, s.2) }
    }

    /// Ask for a file and save the spectrum there as a picture. `n` tells several structures'
    /// spectra apart.
    fn nmr_save_picture(&mut self, r: &NmrResult, n: Option<usize>, ctx: &egui::Context) {
        let name = match self.path.as_ref().and_then(|p| p.file_stem()) {
            Some(s) => s.to_string_lossy().to_string(),
            None => self.untitled_name(),
        };
        let nucleus = match self.nmr_nucleus {
            13 => "13C",
            15 => "15N",
            19 => "19F",
            31 => "31P",
            _ => "1H",
        };
        let n = n.map(|n| format!(" structure {}", n)).unwrap_or_default();
        let f = rfd::FileDialog::new()
            .set_title(tr("Save Spectrum as Picture"))
            .set_file_name(format!("{}{} {} NMR.png", name, n, nucleus))
            .add_filter("PNG (*.png)", &["png"])
            .add_filter("JPEG (*.jpg)", &["jpg", "jpeg"])
            .add_filter("TIFF (*.tif)", &["tif", "tiff"])
            .add_filter(tr("SVG picture (*.svg)"), &["svg"])
            .add_filter("PDF (*.pdf)", &["pdf"])
            .add_filter(tr("Encapsulated PostScript (*.eps)"), &["eps"])
            .save_file();
        let Some(mut p) = f else { return };
        if p.extension().is_none() {
            p.set_extension("png");
        }
        match spectrum::save(&self.nmr_spectrum(r), ctx, &p) {
            Ok(()) => self.status(trf!("Saved the spectrum as {}", file_name(&p))),
            Err(e) => self.status(trf!("Could not save the spectrum: {}", e)),
        }
    }

    fn nmr_text(&self, r: &NmrResult) -> String {
        let solvent = SOLVENTS[self.nmr_solvent].0;
        let peaks: Vec<Peak> = self.nmr_peaks(r).into_iter().cloned().collect();
        match self.nmr_nucleus {
            13 => nmr::c_text(&peaks, self.nmr_mhz, solvent),
            15 | 19 | 31 => nmr::x_text(&peaks, self.nmr_nucleus, self.nmr_mhz, solvent),
            _ => nmr::h_text(&peaks, self.nmr_mhz, solvent),
        }
    }

    pub(super) fn nmr_ui(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        ui.label(egui::RichText::new(tr("NMR Spectrum (predicted)")).strong());
        // ¹⁵N is offered only when a nitrogen is marked as ¹⁵N (Isotope menu or "15N" label).
        let has_15n = self.doc.atoms.iter().any(|a| a.isotope == 15 && (a.el == 7 || a.label.as_deref().is_some_and(|l| crate::labels::main_element(l) == 7)));
        if self.nmr_nucleus == 15 && !has_15n {
            self.nmr_nucleus = 1;
        }
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.nmr_nucleus, 1, "¹H");
            ui.selectable_value(&mut self.nmr_nucleus, 13, "¹³C");
            ui.selectable_value(&mut self.nmr_nucleus, 19, "¹⁹F");
            ui.selectable_value(&mut self.nmr_nucleus, 31, "³¹P");
            // ¹⁵N only for structures with a nitrogen marked as ¹⁵N.
            if has_15n {
                ui.selectable_value(&mut self.nmr_nucleus, 15, "¹⁵N").on_hover_text(tr("¹⁵N spectrum of the ¹⁵N-labelled nitrogens"));
            }
            ui.separator();
            egui::ComboBox::from_id_salt("nmr-mhz").selected_text(trf!("{} MHz", self.nmr_mhz)).width(80.0).show_ui(ui, |ui| {
                for f in [300, 400, 500, 600, 800] {
                    ui.selectable_value(&mut self.nmr_mhz, f, trf!("{} MHz", f));
                }
            });
            egui::ComboBox::from_id_salt("nmr-solvent").selected_text(SOLVENTS[self.nmr_solvent].0).width(90.0).show_ui(ui, |ui| {
                for (k, s) in SOLVENTS.iter().enumerate() {
                    ui.selectable_value(&mut self.nmr_solvent, k, s.0);
                }
            });
        });
        ui.checkbox(&mut self.nmr_on_structure, tr("Show shifts on the structure"));
        // Partly labelled compounds: the labelled and unlabelled molecules give separate peaks.
        if self.doc.atoms.iter().any(|a| a.isotope != 0) {
            ui.horizontal(|ui| {
                ui.label(tr("Isotope enrichment:"));
                ui.add(egui::DragValue::new(&mut self.nmr_enrich).range(1.0..=100.0).speed(0.5).max_decimals(1).suffix(" %"))
                    .on_hover_text(tr("Share of molecules carrying the label. Below 100 %, a ¹⁵N–H shows as a doublet (labelled) over a singlet (unlabelled)."));
            });
        }
        let res = self.nmr_results();
        let open = self.selected_or_all_atoms().into_iter().any(|i| crate::variable::is_point(&self.doc, i));
        if open {
            ui.add_space(8.0);
            ui.label(tr("A structure with a variable attachment stands for several compounds, so it has no predicted spectrum."));
        }
        if res.is_empty() {
            if !open {
                ui.add_space(8.0);
                ui.label(tr("Draw a structure to see its predicted ¹H and ¹³C NMR spectra here."));
            }
            return;
        }
        let mut hover: Vec<usize> = Vec::new();
        let hetero = matches!(self.nmr_nucleus, 15 | 19 | 31);
        if hetero && res.iter().all(|r| self.nmr_peaks(r).is_empty()) {
            ui.add_space(8.0);
            ui.label(if self.nmr_nucleus == 19 { tr("There is no fluorine in the drawing (or the selection).") } else { tr("There is no phosphorus in the drawing (or the selection).") });
            return;
        }
        for (k, r) in res.iter().enumerate() {
            let peaks = self.nmr_peaks(r);
            // Structures without the element are left out of ¹⁹F and ³¹P.
            if hetero && peaks.is_empty() {
                continue;
            }
            egui::Frame::group(ui.style()).fill(look::card(ui)).show(ui, |ui| {
                ui.set_width(ui.available_width());
                if res.len() > 1 {
                    ui.label(egui::RichText::new(trf!("Structure {}", k + 1)).color(look::muted(ui)));
                }
                if peaks.is_empty() && matches!(self.nmr_nucleus, 15 | 19 | 31) {
                    ui.label(egui::RichText::new(if self.nmr_nucleus == 19 { tr("No fluorine in this structure.") } else { tr("No phosphorus in this structure.") }).color(look::muted(ui)));
                    return;
                }
                if let Some(a) = nmr_plot(ui, &self.nmr_spectrum(r)) {
                    hover = a;
                }
                match self.nmr_nucleus {
                    19 => {
                        ui.label(egui::RichText::new(tr("δ from CFCl₃; couplings to H and P shown, F–F couplings not modelled.")).small().color(look::muted(ui)));
                    }
                    15 => {
                        ui.label(egui::RichText::new(tr("δ from liquid NH₃ (subtract 380.5 for the CH₃NO₂ scale); proton-decoupled (¹⁵N{¹H}); only ¹⁵N-labelled nitrogens are shown.")).small().color(look::muted(ui)));
                    }
                    31 => {
                        ui.label(egui::RichText::new(tr("δ from 85% H₃PO₄; proton-decoupled (³¹P{¹H}), couplings to F and P shown.")).small().color(look::muted(ui)));
                    }
                    _ => {}
                }
                ui.add_space(4.0);
                let coarse = self.nmr_nucleus != 1;
                let nucleus_sym = match self.nmr_nucleus {
                    13 => "C",
                    19 => "F",
                    31 => "P",
                    15 => "N",
                    _ => "H",
                };
                egui::Grid::new(("nmr-peaks", k)).num_columns(5).striped(true).spacing(vec2(12.0, 2.0)).show(ui, |ui| {
                    for h in [tr("δ (ppm)"), tr("Mult."), tr("J (Hz)"), nucleus_sym, tr("Group")] {
                        ui.label(egui::RichText::new(h).strong());
                    }
                    ui.end_row();
                    for p in &peaks {
                        let r1 = ui.label(if coarse { format!("{:.1}", p.shift) } else { format!("{:.2}", p.shift) });
                        let r2 = ui.label(&p.mult);
                        let r3 = ui.label(if p.j.is_empty() || p.mult == "m" { "—".to_string() } else { p.j.iter().map(|j| format!("{:.1}", j)).collect::<Vec<_>>().join(", ") });
                        let r4 = ui.label(nmr::count_text(p));
                        let r5 = if p.learned > 0 {
                            ui.label(format!("{} ✓", crate::nmr::surroundings(&p.what))).on_hover_text(trn!(p.learned, "Corrected with measured spectra: {} article has compounds with the same surroundings", "Corrected with measured spectra: {} articles have compounds with the same surroundings", p.learned))
                        } else {
                            ui.label(crate::nmr::surroundings(&p.what))
                        };
                        if [r1, r2, r3, r4, r5].iter().any(|r| r.hovered()) {
                            hover = p.atoms.clone();
                        }
                        ui.end_row();
                    }
                });
                ui.add_space(4.0);
                ui.horizontal(|ui| {
                    if ui.button(tr("Copy peak list")).on_hover_text(tr("Copy the peaks as written in an experimental section")).clicked() {
                        ctx.copy_text(self.nmr_text(r));
                        self.status(tr("Copied the predicted NMR peaks"));
                    }
                    if ui.button(tr("Paste")).on_hover_text(tr("Add the peak list as text under the structure")).clicked() {
                        let text = self.nmr_text(r);
                        let sel = Selection { atoms: r.atoms.iter().copied().collect(), ..Default::default() };
                        let old = std::mem::replace(&mut self.sel, sel);
                        self.caption_below(text, false, ctx);
                        self.sel = old;
                        self.status(tr("Pasted the predicted NMR peaks under the structure"));
                    }
                    if ui.button(tr("Save picture…")).on_hover_text(tr("Save this spectrum as a picture (PNG, JPEG, TIFF, SVG, PDF or EPS)")).clicked() {
                        self.nmr_save_picture(r, (res.len() > 1).then_some(k + 1), ctx);
                    }
                });
                if !r.p.skipped.is_empty() {
                    ui.colored_label(look::warn(ui), trf!("Not included (label not understood): {}", r.p.skipped.join(", ")));
                }
            });
            ui.add_space(4.0);
        }
        self.nmr_hover = hover;
        ui.add_space(4.0);
        ui.label(
            egui::RichText::new(
                tr("Estimated offline from increment rules and the measured shifts of about 23,000 published compounds; ✓ marks atoms whose surroundings occur among them. Typical error: ±0.1–0.2 ppm for ¹H, ±1–3 ppm for ¹³C, about ±0.7 ppm for OH and NH, which depend on solvent and concentration. \
                 Equivalent atoms share a peak; diastereotopic protons, long-range couplings and second-order effects are not modelled."),
            )
            .small()
            .color(look::muted(ui)),
        );
    }

    /// Shifts written next to the atoms on the canvas while the NMR tab is open.
    pub(super) fn draw_nmr_labels(&mut self, painter: &egui::Painter) {
        if !(self.show_panel && self.tab == Tab::Nmr && self.nmr_on_structure) {
            return;
        }
        let res = self.nmr_results();
        let mut by_atom: HashMap<usize, Vec<String>> = HashMap::new();
        for r in res.iter() {
            for p in self.nmr_peaks(r) {
                let t = if self.nmr_nucleus != 1 { format!("{:.1}", p.shift) } else { format!("{:.2}", p.shift) };
                for &a in &p.atoms {
                    let v = by_atom.entry(a).or_default();
                    if !v.contains(&t) {
                        v.push(t.clone());
                    }
                }
            }
        }
        let size = (10.0 * self.zoom.sqrt()).clamp(9.0, 15.0);
        let font = egui::FontId::proportional(size);
        for (a, texts) in by_atom {
            let Some(at) = self.doc.atoms.get(a) else { continue };
            let p = self.to_screen(at.pos);
            // Put the number on the open side of the atom.
            let dir = if self.doc.degree(a) > 0 { self.doc.free_direction(a) } else { vec2(0.0, -1.0) };
            let q = p + dir * (BOND_LEN * 0.42 * self.zoom).max(14.0);
            let hot = self.nmr_hover.contains(&a);
            let col = if hot { Color32::from_rgb(220, 90, 30) } else { NMR_BLUE };
            if hot {
                painter.circle_stroke(p, (BOND_LEN * 0.22 * self.zoom).max(7.0), egui::Stroke::new(2.0, col));
            }
            painter.text(q, egui::Align2::CENTER_CENTER, texts.join(" / "), font.clone(), col);
        }
    }
}

/// The spectrum in the panel, with the details of the peak under the pointer. Returns the atoms
/// of that peak.
fn nmr_plot(ui: &mut egui::Ui, s: &Spectrum) -> Option<Vec<usize>> {
    let (rect, resp) = ui.allocate_exact_size(vec2(ui.available_width(), 182.0), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    let mut cv = render::EguiCanvas { painter: &painter, origin: Pos2::ZERO, zoom: 1.0 };
    // On the panel's background, light or dark.
    let colors = spectrum::Look { axis: look::muted(ui), label: look::ink(ui), solvent: look::muted(ui), ..spectrum::PANEL };
    let k = spectrum::draw(&mut cv, rect, s, &colors, resp.hover_pos().map(|h| h.x))?;
    let pk = s.peaks[k];
    let j = if pk.j.is_empty() || pk.mult == "m" { String::new() } else { format!(", J = {} Hz", pk.j.iter().map(|j| format!("{:.1}", j)).collect::<Vec<_>>().join(", ")) };
    let n = format!("{} {}", pk.count, match s.nucleus {
        13 => "C",
        19 => "F",
        31 => "P",
        15 => "N",
        _ => "H",
    });
    resp.on_hover_text(trf!("δ {:.2} ppm  ·  {}{}  ·  {}  ·  {}", pk.shift, pk.mult, j, n, crate::nmr::surroundings(&pk.what)));
    Some(pk.atoms.clone())
}
