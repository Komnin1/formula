//! The drawing and the side panels shown without a screen.

use super::*;

/// One frame for each side panel, with nothing and with everything selected.
pub(crate) fn show_on_every_panel(ctx: &egui::Context, doc: &Doc) {
    let all = Selection {
        atoms: (0..doc.atoms.len()).collect(),
        arrows: (0..doc.arrows.len()).collect(),
        captions: (0..doc.captions.len()).collect(),
        shapes: (0..doc.shapes.len()).collect(),
    };
    for tab in [Tab::Analysis, Tab::Properties, Tab::Info, Tab::Names, Tab::Sequence, Tab::Nmr, Tab::Style, Tab::Shape] {
        for sel in [&Selection::default(), &all] {
            let mut app = App::another(1, None);
            (app.doc, app.sel, app.tab) = (doc.clone(), sel.clone(), tab);
            let input = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1280.0, 800.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                let ctx = ui.ctx().clone();
                app.tidy_selection();
                app.update_analysis();
                egui::Panel::bottom("status").show(ui, |ui| app.status_bar(ui));
                egui::Panel::right("side").default_size(300.0).show(ui, |ui| app.side_panel(ui, &ctx));
                egui::CentralPanel::default().show(ui, |ui| app.canvas_ui(ui, &ctx));
            });
            out.textures_delta.clear();
        }
    }
}

/// A drawing with each text as a caption, as the label of an atom, and typed as such a label.
pub(crate) fn drawing_of_texts<'a>(texts: impl IntoIterator<Item = &'a str>) -> Doc {
    let mut app = App::another(1, None);
    for (k, text) in texts.into_iter().enumerate() {
        let at = vec2(40.0 + 90.0 * (k % 5) as f32, 40.0 + 40.0 * (k / 5) as f32);
        let mut d = formats::parse_smiles("CC.CC").unwrap();
        d.atoms[1].label = Some(text.into());
        let first = app.doc.atoms.len();
        app.doc.merge(&d, at);
        app.apply_label(first + 3, text);
        let (text, formula) = (text.to_string(), k % 2 == 0);
        app.doc.captions.push(Caption {
            pos: pos2(at.x, at.y + 400.0),
            text,
            size: 10.0,
            bold: false,
            italic: false,
            serif: false,
            formula,
            color: None,
            extra: None,
            seq: None,
            align: Default::default(),
            marks: Vec::new(),
            grouped: 0,
        });
    }
    app.doc
}

pub(crate) fn context() -> egui::Context {
    let ctx = egui::Context::default();
    setup_fonts(&ctx, None);
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    ctx
}

/// Any text may stand on a page. A caption "Na0Cl" closed the app while the name panel was shown,
/// a label "CO0" (with a zero) filled the memory, and "C2147483647" kept the app busy for good.
#[test]
fn any_text_is_shown_on_every_panel() {
    let ctx = context();
    for l in ["C4294967296H3", "C2147483647", "CO0", "CO0H", "PO0", "C00H"] {
        assert!(labels::tokenize(l).is_none(), "{l}");
    }
    assert_eq!(labels::tokenize("(CH2)1000CH3").map(|t| t.iter().map(|x| x.count).max()), Some(Some(1000)));
    for texts in [
        ["Na0Cl", "Al4294967296(SO4)3", "CuSO4·0H2O", "CuSO4·4294967296H2O", "C4294967296H10"],
        ["(CH2)0CH3", "(CH2)4294967296CH3", "CH0", "²³Na⁺", "C4H9"],
        ["CO0", "PO0", "NO0", "CO0H", "N–O0"],
        ["((((", "·", "1′,⁵²", "\u{301}", " "],
        ["H2SO4, Δ", "1) NaH; 2) MeI", "{n}", "−", "Ξ"],
        ["C2147483647", "C1000000", "((CH2)9999)9999CH3", "CH99999999999999999999", "(C2147483647)2"],
        ["BF41000", "B5000", "(CH2)99999CH3", "SiMe50000", "((((CF2)99999)99999)99999)99999"],
    ] {
        show_on_every_panel(&ctx, &drawing_of_texts(texts));
    }
}
