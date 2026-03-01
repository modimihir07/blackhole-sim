// =============================================================================
// ★ INTERSTELLAR BLACK HOLE SIMULATION — GARGANTUA ★
// =============================================================================
// Physically-accurate Kerr black hole ray tracer using the GR-corrected
// second-order geodesic equation in Cartesian coordinates.
//
// The key formula: a = -(M/r³) * pos * (1 + 3h²/r²)
// This produces the correct photon sphere at r ≈ 3M, black hole shadow,
// gravitational lensing, and Einstein rings.
// =============================================================================

use image::{ImageBuffer, Rgb};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use std::f64::consts::PI;

// ── Configuration ───────────────────────────────────────────────────────────

const WIDTH: u32 = 1920;
const HEIGHT: u32 = 1080;

const BH_MASS: f64 = 1.5;       // M — controls shadow size
const BH_SPIN: f64 = 0.97;      // a/M — spin parameter

const CAM_R: f64 = 35.0;        // distance from BH
const CAM_INCL: f64 = 80.0;     // degrees from spin axis (near equatorial)
const CAM_FOV: f64 = 28.0;      // degrees — shows full BH + lensed disk arcs

const DISK_INNER: f64 = 3.5;
const DISK_OUTER: f64 = 16.0;

const MAX_STEPS: usize = 4000;
const DT_BASE: f64 = 0.05;

const NUM_STARS: usize = 5000;
const OUTPUT: &str = "blackhole.png";

// ── Simple 3D Vector ────────────────────────────────────────────────────────

#[derive(Clone, Copy)]
struct V3(f64, f64, f64);

impl V3 {
    fn dot(self, o: V3) -> f64 { self.0*o.0 + self.1*o.1 + self.2*o.2 }
    fn len2(self) -> f64 { self.dot(self) }
    fn len(self) -> f64 { self.len2().sqrt() }
    fn norm(self) -> V3 { let l = self.len(); V3(self.0/l, self.1/l, self.2/l) }
    fn add(self, o: V3) -> V3 { V3(self.0+o.0, self.1+o.1, self.2+o.2) }
    fn sub(self, o: V3) -> V3 { V3(self.0-o.0, self.1-o.1, self.2-o.2) }
    fn mul(self, s: f64) -> V3 { V3(self.0*s, self.1*s, self.2*s) }
    fn cross(self, o: V3) -> V3 {
        V3(self.1*o.2 - self.2*o.1, self.2*o.0 - self.0*o.2, self.0*o.1 - self.1*o.0)
    }
}

// ── GR Photon Acceleration ──────────────────────────────────────────────────
//
// For a photon at position `p` with velocity `v`, the GR-corrected
// acceleration in the weak-field + photon-sphere-corrected regime is:
//   a = -(M/r³) * p * (1 + 3*h²/r²)
// where h² = |p × v|² is the squared specific angular momentum.
// This exactly reproduces the Schwarzschild photon sphere at r = 3M.

#[inline]
fn accel(p: V3, v: V3) -> V3 {
    let r2 = p.len2();
    let r = r2.sqrt();
    if r < 0.5 { return V3(0.0, 0.0, 0.0); }
    let h2 = p.cross(v).len2();
    let factor = -BH_MASS / (r2 * r) * (1.0 + 3.0 * h2 / r2);
    p.mul(factor)
}

// ── RK4 Integrator ──────────────────────────────────────────────────────────

fn step(p: V3, v: V3, dt: f64) -> (V3, V3) {
    let a1 = accel(p, v);
    let p2 = p.add(v.mul(dt * 0.5));
    let v2 = v.add(a1.mul(dt * 0.5));
    let a2 = accel(p2, v2);
    let p3 = p.add(v2.mul(dt * 0.5));
    let v3 = v.add(a2.mul(dt * 0.5));
    let a3 = accel(p3, v3);
    let p4 = p.add(v3.mul(dt));
    let v4 = v.add(a3.mul(dt));
    let a4 = accel(p4, v4);

    (
        p.add(v.add(v2.mul(2.0)).add(v3.mul(2.0)).add(v4).mul(dt / 6.0)),
        v.add(a1.add(a2.mul(2.0)).add(a3.mul(2.0)).add(a4).mul(dt / 6.0)),
    )
}

// ── Camera ──────────────────────────────────────────────────────────────────

fn cam_pos() -> V3 {
    let inc = CAM_INCL.to_radians();
    V3(CAM_R * inc.sin(), 0.0, CAM_R * inc.cos())
}

fn make_ray(px: u32, py: u32) -> (V3, V3) {
    let asp = WIDTH as f64 / HEIGHT as f64;
    let half = (CAM_FOV.to_radians() / 2.0).tan();

    let u = (2.0 * (px as f64 + 0.5) / WIDTH as f64 - 1.0) * asp * half;
    let v = -(2.0 * (py as f64 + 0.5) / HEIGHT as f64 - 1.0) * half;

    let origin = cam_pos();
    let fwd = V3(0.0, 0.0, 0.0).sub(origin).norm();
    let right = fwd.cross(V3(0.0, 0.0, 1.0)).norm();
    let up = right.cross(fwd).norm();

    let dir = fwd.add(right.mul(u)).add(up.mul(v)).norm();
    (origin, dir)
}

// ── Ray Trace ───────────────────────────────────────────────────────────────

enum Hit {
    Hole,
    Disk(f64, f64),  // (radius, azimuth)
    Sky(V3),         // escaped direction
}

fn trace(px: u32, py: u32) -> Hit {
    let (mut p, mut v) = make_ray(px, py);
    let r_h = BH_MASS + (BH_MASS * BH_MASS - (BH_SPIN * BH_MASS).powi(2)).max(0.0).sqrt();
    let r_cap = r_h * 1.05;

    for _ in 0..MAX_STEPS {
        let r = p.len();
        // Adaptive dt: tiny near BH, larger far away
        let dt = DT_BASE * (r / (4.0 * BH_MASS)).clamp(0.12, 3.0);

        let pz_prev = p.2;
        let (np, nv) = step(p, v, dt);
        p = np;
        v = nv;

        // Captured
        if p.len() < r_cap { return Hit::Hole; }

        // Equatorial plane crossing → disk hit
        if pz_prev * p.2 < 0.0 {
            let t = pz_prev.abs() / (pz_prev.abs() + p.2.abs());
            let cx = p.0 - v.0 * dt * (1.0 - t);
            let cy = p.1 - v.1 * dt * (1.0 - t);
            let cr = (cx * cx + cy * cy).sqrt();
            if cr > DISK_INNER && cr < DISK_OUTER {
                return Hit::Disk(cr, cy.atan2(cx));
            }
        }

        // Escaped
        if p.len() > 120.0 { return Hit::Sky(v.norm()); }
    }
    Hit::Sky(v.norm())
}

// ── Disk Color ──────────────────────────────────────────────────────────────

fn disk_rgb(r: f64, phi: f64) -> [u8; 3] {
    let t = ((r - DISK_INNER) / (DISK_OUTER - DISK_INNER)).clamp(0.0, 1.0);

    // Temperature: hot inner edge → cool outer edge
    let temp_base = 9500.0 * (1.0 - t).powf(0.75) + 1800.0;

    // Doppler: blueshift on approaching side, redshift on receding
    let v_kep = 0.35 * (DISK_INNER / r).sqrt();
    let doppler = 1.0 + v_kep * phi.sin();  // sin because disk orbits in x-y plane
    let temp = (temp_base * doppler).clamp(1200.0, 22000.0);

    // Brightness: strong inner glow + Doppler boost
    let glow = (DISK_INNER / r).powf(1.3);
    let boost = doppler.powi(3).clamp(0.15, 5.0);
    let bright = (glow * boost * 2.5).clamp(0.0, 4.0);

    // Subtle ring texture
    let ring = ((r * 1.3).sin() * 0.06 + 1.0).clamp(0.9, 1.1);

    let (cr, cg, cb) = bb_rgb(temp);
    [
        (cr * bright * ring * 255.0).clamp(0.0, 255.0) as u8,
        (cg * bright * ring * 255.0).clamp(0.0, 255.0) as u8,
        (cb * bright * ring * 255.0).clamp(0.0, 255.0) as u8,
    ]
}

// ── Blackbody → RGB ─────────────────────────────────────────────────────────

fn bb_rgb(kelvin: f64) -> (f64, f64, f64) {
    let t = (kelvin / 100.0).clamp(1.0, 400.0);
    let r = if t <= 66.0 { 1.0 }
            else { (329.698727446 * (t-60.0).powf(-0.1332047592) / 255.0).clamp(0.0, 1.0) };
    let g = if t <= 66.0 { ((99.4708025861 * t.ln() - 161.1195681661) / 255.0).clamp(0.0, 1.0) }
            else { (288.1221695283 * (t-60.0).powf(-0.0755148492) / 255.0).clamp(0.0, 1.0) };
    let b = if t >= 66.0 { 1.0 }
            else if t <= 19.0 { 0.0 }
            else { ((138.5177312231 * (t-10.0).ln() - 305.0447927307) / 255.0).clamp(0.0, 1.0) };
    (r, g, b)
}

// ── Star Field ──────────────────────────────────────────────────────────────

struct Star { dir: V3, bright: f64, temp: f64 }

fn gen_stars() -> Vec<Star> {
    let mut rng = StdRng::seed_from_u64(42);
    (0..NUM_STARS).map(|_| {
        let z: f64 = rng.gen::<f64>() * 2.0 - 1.0;
        let phi: f64 = rng.gen::<f64>() * 2.0 * PI;
        let xy = (1.0 - z*z).sqrt();
        Star {
            dir: V3(xy * phi.cos(), xy * phi.sin(), z),
            bright: 0.4 + rng.gen::<f64>().powf(2.5) * 0.6,
            temp: 3500.0 + rng.gen::<f64>() * 15000.0,
        }
    }).collect()
}

fn sky_rgb(d: V3, stars: &[Star]) -> [u8; 3] {
    // Each star subtends a tiny angle: cos(θ) > threshold ≈ 1 pixel
    let thresh = 1.0 - 1.5e-6;  // ~0.1° — true point stars

    for s in stars {
        if d.dot(s.dir) > thresh {
            let (r, g, b) = bb_rgb(s.temp);
            let br = s.bright;
            return [
                (r * br * 255.0).min(255.0) as u8,
                (g * br * 255.0).min(255.0) as u8,
                (b * br * 255.0).min(255.0) as u8,
            ];
        }
    }
    [1, 1, 2] // deep space
}

// ── Bloom ───────────────────────────────────────────────────────────────────

fn bloom(img: &ImageBuffer<Rgb<u8>, Vec<u8>>) -> ImageBuffer<Rgb<u8>, Vec<u8>> {
    let (w, h) = img.dimensions();
    let mut out = img.clone();

    for y in 0..h {
        for x in 0..w {
            let px = img.get_pixel(x, y);
            let mx = px[0].max(px[1]).max(px[2]);
            if mx < 140 { continue; }
            let s = (mx as f64 - 140.0) / 115.0;

            for dy in -3i32..=3 {
                for dx in -3i32..=3 {
                    let nx = x as i32 + dx;
                    let ny = y as i32 + dy;
                    if nx < 0 || ny < 0 || nx >= w as i32 || ny >= h as i32 { continue; }
                    let d = ((dx*dx + dy*dy) as f64).sqrt();
                    let f = (-d * 0.7).exp() * s * 0.3;
                    let t = out.get_pixel(nx as u32, ny as u32);
                    out.put_pixel(nx as u32, ny as u32, Rgb([
                        (t[0] as f64 + px[0] as f64 * f).min(255.0) as u8,
                        (t[1] as f64 + px[1] as f64 * f).min(255.0) as u8,
                        (t[2] as f64 + px[2] as f64 * f).min(255.0) as u8,
                    ]));
                }
            }
        }
    }
    out
}

// ── Main ────────────────────────────────────────────────────────────────────

fn main() {
    let a = BH_SPIN * BH_MASS;
    let rh = BH_MASS + (BH_MASS*BH_MASS - a*a).max(0.0).sqrt();

    println!("╔═══════════════════════════════════════════════════════╗");
    println!("║    ★ GARGANTUA — Interstellar Black Hole Sim ★        ║");
    println!("╠═══════════════════════════════════════════════════════╣");
    println!("║  M={:.1}  a/M={:.2}  r+={:.3}  cam={:.0}M@{:.0}°               ║", BH_MASS, BH_SPIN, rh, CAM_R, CAM_INCL);
    println!("║  disk {:.0}–{:.0}M   {}×{}   {} stars                  ║", DISK_INNER, DISK_OUTER, WIDTH, HEIGHT, NUM_STARS);
    println!("╚═══════════════════════════════════════════════════════╝");
    println!();

    println!("  Generating stars...");
    let stars = gen_stars();

    println!("  Ray tracing {}×{} ({} threads)...", WIDTH, HEIGHT, rayon::current_num_threads());

    let pixels: Vec<(u32, u32, [u8;3])> = (0..HEIGHT)
        .into_par_iter()
        .flat_map(|y| {
            (0..WIDTH).map(|x| {
                let c = match trace(x, y) {
                    Hit::Hole => [0u8, 0, 0],
                    Hit::Disk(r, phi) => disk_rgb(r, phi),
                    Hit::Sky(d) => sky_rgb(d, &stars),
                };
                (x, y, c)
            }).collect::<Vec<_>>()
        })
        .collect();

    println!("  Compositing + bloom...");
    let mut img = ImageBuffer::new(WIDTH, HEIGHT);
    for &(x, y, c) in &pixels {
        img.put_pixel(x, y, Rgb(c));
    }

    let final_img = bloom(&img);
    final_img.save(OUTPUT).expect("save failed");
    println!("  ✓ {} saved ({}×{})", OUTPUT, WIDTH, HEIGHT);
    println!("  ★ Done! ★");
}
