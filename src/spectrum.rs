//! Drawing of a predicted NMR spectrum: in the side panel, and as a picture file.
//!
//! Every line of every multiplet is a Lorentzian, as in a measured spectrum, and the curve shown
//! is their sum. The area under a peak follows the number of nuclei, so a broad O–H is low.

use crate::nmr::{self, Peak};
use crate::lang::tr;
use crate::render::{Canvas, Face, SvgCanvas};
use egui::{Color32, Pos2, Rect, Vec2, pos2, vec2};

/// What to draw: the peaks and how they were "measured".
pub struct Spectrum<'a> {
    pub peaks: Vec<&'a Peak>,
    /// 1, 13, 15, 19 or 31.
    pub nucleus: u8,
    /// The spectrometer's ¹H frequency.
    pub mhz: u32,
    /// The solvent's name and its residual ¹H and ¹³C peaks.
    pub solvent: &'a str,
    pub residual: (Option<f64>, Option<f64>),
}

/// The parts that differ between the side panel and a picture.
pub struct Look {
    /// Space around the plot.
    pub left_top: Vec2,
    pub right_bottom: Vec2,
    pub font: f32,
    /// Rows of shift labels above the peaks.
    pub label_rows: usize,
    /// Width of the curve, and the least width a peak is drawn with (at half its height).
    pub stroke: f32,
    pub min_width: f32,
    pub axis: Color32,
    /// The shifts over the peaks, and the solvent's name over its peak.
    pub label: Color32,
    pub solvent: Color32,
    pub axis_title: &'static str,
    /// A heading such as "¹H NMR (predicted, 400 MHz, CDCl₃)".
    pub title: bool,
    /// The text will be shown in Arial or Helvetica.
    pub helvetica: bool,
}

pub const PANEL: Look = Look {
    left_top: vec2(10.0, 18.0),
    right_bottom: vec2(10.0, 30.0),
    font: 10.0,
    label_rows: 1,
    stroke: 1.2,
    min_width: 2.0,
    axis: Color32::from_gray(150),
    label: Color32::from_gray(60),
    solvent: Color32::from_gray(150),
    axis_title: txt!("δ (ppm)"),
    title: false,
    helvetica: false,
};

const PICTURE: Look = Look {
    left_top: vec2(20.0, 80.0),
    right_bottom: vec2(20.0, 44.0),
    font: 11.0,
    label_rows: 3,
    stroke: 0.9,
    min_width: 0.8,
    axis: Color32::from_gray(70),
    label: Color32::from_gray(60),
    solvent: Color32::from_gray(150),
    axis_title: "ppm",
    title: true,
    helvetica: true,
};

/// Size of a picture in points.
const PICTURE_SIZE: Vec2 = vec2(800.0, 360.0);

const TRACE: Color32 = Color32::from_rgb(40, 110, 220);
const HOT: Color32 = Color32::from_rgb(220, 90, 30);

impl Spectrum<'_> {
    fn name(&self) -> &'static str {
        match self.nucleus {
            13 => "¹³C",
            15 => "¹⁵N{¹H}",
            19 => "¹⁹F",
            31 => "³¹P{¹H}",
            _ => "¹H",
        }
    }

    /// The spectrometer's frequency for this nucleus.
    fn freq(&self) -> f64 {
        self.mhz as f64
            * match self.nucleus {
                19 => 0.9408,
                31 => 0.4048,
                15 => 0.1013,
                13 => 0.2515,
                _ => 1.0,
            }
    }

    /// Left and right ends of the axis (ppm) and the distance between its numbers.
    fn range(&self) -> (f64, f64, f64) {
        let max_s = self.peaks.iter().map(|x| x.shift).fold(f64::MIN, f64::max);
        let min_s = self.peaks.iter().map(|x| x.shift).fold(f64::MAX, f64::min);
        match self.nucleus {
            // ¹⁵N, ¹⁹F and ³¹P: wide, signed ppm ranges around the peaks.
            15 | 19 | 31 => {
                let (a, b) = if self.peaks.is_empty() { (-50.0, 50.0) } else { (min_s - 20.0, max_s + 20.0) };
                let span = (b - a).max(80.0);
                let step = [5.0, 10.0, 20.0, 50.0, 100.0].into_iter().find(|s| span / s <= 8.0).unwrap_or(200.0);
                let mid = (a + b) / 2.0;
                (((mid - span / 2.0) / step).floor() * step, ((mid + span / 2.0) / step).ceil() * step, step)
            }
            13 => ((min_s - 10.0).min(0.0).floor(), if max_s > 190.0 { 220.0 } else { 200.0 }, 20.0),
            _ => ((min_s - 0.5).min(0.0).floor(), (max_s + 0.5).max(10.0).ceil(), 1.0),
        }
    }

    /// The lines of a peak (ppm, area) and their natural width at half height (Hz).
    fn lines(&self, pk: &Peak) -> (Vec<(f64, f64)>, f64) {
        let f = self.freq();
        let mut l = if self.nucleus == 13 && pk.pattern.is_empty() { vec![(pk.shift, pk.count as f64)] } else { nmr::lines(pk, f) };
        // A ¹³C-enriched carbon stands far above natural-abundance peaks.
        if self.nucleus == 13 && pk.what.contains("(¹³C)") {
            for x in &mut l {
                x.1 *= 5.0;
            }
        }
        let hz = if pk.mult.starts_with("br") {
            25.0
        } else if pk.mult == "m" && l.len() > 1 {
            // Unresolved: one hump rather than separate lines.
            1.0 + (l[1].0 - l[0].0).abs() * f
        } else {
            1.0
        };
        (l, hz)
    }
}

/// One Lorentzian on the page: position, half its width at half height, and height.
struct Line {
    x: f32,
    g: f32,
    h: f32,
}

/// The sum of the lines along the axis, as (x, height), left to right.
fn curve(lines: &[Line], left: f32, right: f32) -> Vec<(f32, f32)> {
    // Evenly spaced points, with more around every line so its tip and flanks are smooth.
    let n = ((right - left) / 1.0).ceil().max(1.0) as usize;
    let mut xs: Vec<f32> = (0..=n).map(|i| left + (right - left) * i as f32 / n as f32).collect();
    let mut seen: Vec<(i32, i32)> = Vec::new();
    for l in lines {
        let key = ((l.x * 20.0).round() as i32, (l.g * 20.0).round() as i32);
        if seen.contains(&key) {
            continue;
        }
        seen.push(key);
        xs.extend([0.0f32, 0.3, 0.6, 1.0, 1.5, 2.2, 3.2, 5.0, 8.0].iter().flat_map(|d| [l.x - d * l.g, l.x + d * l.g]).filter(|x| (left..=right).contains(x)));
    }
    xs.sort_by(f32::total_cmp);
    xs.dedup_by(|a, b| (*a - *b).abs() < 0.02);
    let mut ys = vec![0.0f32; xs.len()];
    for l in lines {
        // Beyond 60 half-widths a line adds less than 0.03 % of its height.
        let from = xs.partition_point(|x| *x < l.x - 60.0 * l.g);
        let to = xs.partition_point(|x| *x <= l.x + 60.0 * l.g);
        for k in from..to {
            let d = (xs[k] - l.x) / l.g;
            ys[k] += l.h / (1.0 + d * d);
        }
    }
    xs.into_iter().zip(ys).collect()
}

/// Width of text. A picture's text is in Arial or Helvetica (the same widths), which the app's
/// own font doesn't match.
fn width(cv: &mut dyn Canvas, s: &str, size: f32, look: &Look) -> f32 {
    if !look.helvetica {
        return cv.measure(s, size, Face::Regular).x;
    }
    // Widths in 1/1000 of the size, from the space to "~".
    const W: [u16; 95] = [
        278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584,
        584, 584, 556, 1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667,
        611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500,
        722, 500, 500, 500, 334, 260, 334, 584,
    ];
    s.chars().map(|c| (c as usize).checked_sub(32).and_then(|i| W.get(i)).copied().unwrap_or(584) as f32).sum::<f32>() * size / 1000.0
}

/// Text with raised and lowered digits ("¹³C", "DMSO-d₆") drawn as small plain ones: the fonts
/// of PDF and PostScript have no such characters. Returns the width; draws when `at` is given.
fn rich(cv: &mut dyn Canvas, at: Option<Pos2>, s: &str, size: f32, c: Color32, look: &Look) -> f32 {
    let face = Face::Regular;
    let split = |ch: char| -> (char, i8) {
        if let Some(i) = "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|x| x == ch) {
            return ((b'0' + i as u8) as char, 1);
        }
        if let Some(i) = "₀₁₂₃₄₅₆₇₈₉".chars().position(|x| x == ch) {
            return ((b'0' + i as u8) as char, -1);
        }
        (ch, 0)
    };
    let mut runs: Vec<(String, i8)> = Vec::new();
    for ch in s.chars() {
        let (ch, l) = split(ch);
        match runs.last_mut() {
            Some(r) if r.1 == l => r.0.push(ch),
            _ => runs.push((ch.to_string(), l)),
        }
    }
    let mut x = 0.0;
    for (t, l) in runs {
        let sz = if l == 0 { size } else { size * 0.7 };
        let w = width(cv, &t, sz, look);
        if let Some(p) = at {
            let dy = match l {
                1 => -size * 0.08,
                -1 => size * 0.52,
                _ => 0.0,
            };
            cv.text(p + vec2(x, dy), &t, sz, c, face);
        }
        x += w;
    }
    x
}

/// Draw the spectrum in `rect`: ppm axis running right to left, the curve, shift labels and the
/// solvent's residual peak. Returns the peak nearest to `pointer` (an x position), drawn
/// highlighted.
pub fn draw(cv: &mut dyn Canvas, rect: Rect, s: &Spectrum, look: &Look, pointer: Option<f32>) -> Option<usize> {
    let plot = Rect::from_min_max(rect.min + look.left_top, rect.max - look.right_bottom);
    let (lo, hi, step) = s.range();
    let per_ppm = plot.width() / (hi - lo) as f32;
    let x = |ppm: f64| plot.right() - (ppm - lo) as f32 * per_ppm;
    let face = Face::Regular;
    let centred = |cv: &mut dyn Canvas, at: Pos2, t: &str, size: f32, c: Color32| {
        let w = rich(cv, None, t, size, c, look);
        rich(cv, Some(at - vec2(w / 2.0, 0.0)), t, size, c, look);
    };
    let line_h = cv.measure("0", look.font, face).y;

    // Axis.
    cv.line(plot.left_bottom(), plot.right_bottom(), 1.0, look.axis);
    let mut t = (lo / step).ceil() * step;
    while t <= hi + 1e-9 {
        let px = x(t);
        cv.line(pos2(px, plot.bottom()), pos2(px, plot.bottom() + 3.0), 1.0, look.axis);
        centred(cv, pos2(px, plot.bottom() + 4.0), &format!("{}", t as i32).replace('-', "−"), look.font, look.axis);
        t += step;
    }
    centred(cv, pos2(plot.center().x, rect.bottom() - 1.0 - line_h), if look.title { look.axis_title } else { tr(look.axis_title) }, look.font, look.axis);
    if look.title {
        let text = format!("{} NMR (predicted, {} MHz, {})", s.name(), s.freq().round() as u32, s.solvent);
        rich(cv, Some(rect.min + vec2(look.left_top.x, 12.0)), &text, look.font * 1.2, Color32::from_gray(40), look);
    }

    // The curve sits just above the axis line.
    let base = plot.bottom() - 1.0 - look.stroke / 2.0;
    let room = base - plot.top();
    let trace = |cv: &mut dyn Canvas, pts: &[(f32, f32)], scale: f32, w: f32, c: Color32| {
        let p: Vec<Pos2> = pts.iter().map(|(x, h)| pos2(*x, base - h * scale)).collect();
        if p.len() > 1 {
            cv.polyline(&p, w, c);
        }
    };
    // Half the width of a line: its own, plus the least that can be seen at this size.
    let half = |hz: f64| (look.min_width + (hz / s.freq()) as f32 * per_ppm) / 2.0;

    // Residual solvent peak.
    let residual = match s.nucleus {
        1 => s.residual.0,
        13 => s.residual.1,
        _ => None,
    };
    if let Some(ppm) = residual.filter(|p| *p > lo && *p < hi) {
        let px = x(ppm);
        let h = room * 0.25;
        let g = half(1.0);
        let pts = curve(&[Line { x: px, g, h }], (px - 12.0 * g).max(plot.left()), (px + 12.0 * g).min(plot.right()));
        trace(cv, &pts, 1.0, look.stroke, Color32::from_gray(185));
        centred(cv, pos2(px, base - h - 2.0 - line_h), s.solvent, look.font * 0.9, look.solvent);
    }
    if s.peaks.is_empty() {
        return None;
    }

    let near = pointer.and_then(|hx| s.peaks.iter().enumerate().map(|(k, pk)| (k, (x(pk.shift) - hx).abs())).filter(|(_, d)| *d < 8.0).min_by(|a, b| a.1.total_cmp(&b.1)).map(|x| x.0));
    let mut all: Vec<Line> = Vec::new();
    let mut hot = None;
    for (k, pk) in s.peaks.iter().enumerate() {
        let (lines, hz) = s.lines(pk);
        let g = half(hz);
        if Some(k) == near {
            let reach = 3.0 * g + 1.0;
            let (a, b) = lines.iter().fold((f32::MAX, f32::MIN), |(a, b), l| (a.min(x(l.0)), b.max(x(l.0))));
            hot = Some((a - reach, b + reach));
        }
        // Equal areas: a line twice as wide is half as high.
        all.extend(lines.into_iter().map(|(ppm, area)| Line { x: x(ppm), g, h: area as f32 / g }));
    }
    let pts = curve(&all, plot.left(), plot.right());
    let top = pts.iter().map(|p| p.1).fold(0.0f32, f32::max).max(1e-6);
    let scale = room * 0.94 / top;
    trace(cv, &pts, scale, look.stroke, TRACE);
    if let Some((a, b)) = hot {
        let part: Vec<(f32, f32)> = pts.iter().copied().filter(|p| p.0 >= a && p.0 <= b).collect();
        trace(cv, &part, scale, look.stroke + 0.6, HOT);
    }

    // Shift labels, strongest first, without overlaps; those that don't fit go a row higher.
    let mut order: Vec<usize> = (0..s.peaks.len()).collect();
    order.sort_by(|a, b| s.peaks[*b].count.cmp(&s.peaks[*a].count));
    let mut used: Vec<Rect> = Vec::new();
    let label = look.label;
    for k in order {
        let pk = s.peaks[k];
        let text = if s.nucleus == 1 { format!("{:.2}", pk.shift) } else { format!("{:.1}", pk.shift) }.replace('-', "−");
        let size = vec2(width(cv, &text, look.font, look), line_h);
        for row in 0..look.label_rows {
            let y = plot.top() - 4.0 - size.y - row as f32 * (size.y + 1.0);
            let r = Rect::from_min_size(pos2(x(pk.shift) - size.x / 2.0 - 2.0, y), size + vec2(4.0, 0.0));
            if r.left() < rect.left() || r.right() > rect.right() {
                break;
            }
            if used.iter().any(|u| u.intersects(r)) {
                continue;
            }
            cv.text(r.min + vec2(2.0, 0.0), &text, look.font, label, face);
            used.push(r);
            break;
        }
    }
    near
}

fn svg(s: &Spectrum, ctx: &egui::Context) -> String {
    let z = PICTURE_SIZE;
    let mut cv = SvgCanvas { out: String::new(), ctx, offset: Vec2::ZERO };
    draw(&mut cv, Rect::from_min_size(Pos2::ZERO, z), s, &PICTURE, None);
    format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}pt\" height=\"{h}pt\" viewBox=\"0 0 {w} {h}\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n{}</svg>\n",
        cv.out,
        w = z.x,
        h = z.y
    )
}

/// Save the spectrum as a picture, in the format given by the file's extension.
pub fn save(s: &Spectrum, ctx: &egui::Context, path: &std::path::Path) -> Result<(), String> {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("png").to_ascii_lowercase();
    let page = |ps: bool| crate::export::page(ctx, PICTURE_SIZE, ps, |cv| {
        draw(cv, Rect::from_min_size(Pos2::ZERO, PICTURE_SIZE), s, &PICTURE, None);
    });
    let data = match ext.as_str() {
        "svg" => svg(s, ctx).into_bytes(),
        "pdf" => page(false),
        "eps" | "ps" => page(true),
        "png" | "jpg" | "jpeg" | "gif" | "bmp" | "tif" | "tiff" => {
            // About 300 dpi.
            let (w, h, px) = crate::clip::rasterize_svg(&svg(s, ctx), 4000.0).ok_or(tr("the picture could not be drawn"))?;
            let img = egui::ColorImage::from_rgba_premultiplied([w as usize, h as usize], &px);
            return crate::export::save_image(&img, None, path);
        }
        other => return Err(trf!("unknown picture type .{}", other)),
    };
    std::fs::write(path, data).map_err(|e| e.to_string())
}
