//! Shared helpers for the pythagorean-hodograph 0.2 acceptance suite.
//! LOCKED: the build may not edit any file under tests/accept_* or
//! tests/common/.
#![allow(dead_code)]

#[rustfmt::skip]
pub mod vectors;

use pythagorean_hodograph::{Cx, PlanarPhQuintic, Vec2};

pub fn cx(a: [f64; 2]) -> Cx<f64> {
    Cx::new(a[0], a[1])
}

pub fn v2(a: [f64; 2]) -> Vec2<f64> {
    Vec2::new(a[0], a[1])
}

pub fn planar_from_w(w: [[f64; 2]; 3]) -> PlanarPhQuintic<f64> {
    PlanarPhQuintic::from_preimage(Vec2::new(0.0, 0.0), [cx(w[0]), cx(w[1]), cx(w[2])]).unwrap()
}

pub fn dist2(a: &Vec2<f64>, b: &Vec2<f64>) -> f64 {
    ((a.x - b.x).powi(2) + (a.y - b.y).powi(2)).sqrt()
}

pub fn rel_close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * (1.0 + a.abs().max(b.abs()))
}

/// Deterministic xorshift64* generator, so every run sees the same data.
pub struct Rng(pub u64);
impl Rng {
    pub fn next_f64(&mut self) -> f64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        ((x.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64) / ((1u64 << 53) as f64)
    }
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }
}
