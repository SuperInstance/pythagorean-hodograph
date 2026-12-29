//! Acceptance suite: real-time paths do not allocate (spec §4.2, §10.2).
//! A thread-local counting allocator, so parallel tests do not interfere.
//! LOCKED: do not edit. If a test here looks wrong, stop and report it.

mod common;

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use common::vectors::*;
use common::*;
use pythagorean_hodograph::*;

struct Counting;
thread_local! {
    static ALLOCS: Cell<usize> = const { Cell::new(0) };
}
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let _ = ALLOCS.try_with(|c| c.set(c.get() + 1));
        System.alloc(l)
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        System.dealloc(p, l)
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        let _ = ALLOCS.try_with(|c| c.set(c.get() + 1));
        System.realloc(p, l, n)
    }
}
#[global_allocator]
static GLOBAL: Counting = Counting;

fn count<R>(f: impl FnOnce() -> R) -> (R, usize) {
    let before = ALLOCS.with(|c| c.get());
    let r = f();
    let after = ALLOCS.with(|c| c.get());
    (r, after - before)
}

#[test]
fn m01_curve_evaluation_does_not_allocate() {
    let c = planar_from_w(PLANAR_CURVES[1].w);
    let total = c.total_arc_length();
    let (acc, n) = count(|| {
        let mut acc = 0.0;
        let mut hint = 0.0;
        for i in 0..1000 {
            let t = i as f64 / 999.0;
            acc += c.point(t).x + c.deriv(t).y + c.deriv2(t).x + c.deriv3(t).y;
            acc += c.speed(t) + c.arc_length(t) + c.curvature(t);
            let s = total * t;
            hint = c.param_at_arclength_from(s, hint).unwrap();
            acc += hint + c.param_at_arclength(s).unwrap();
        }
        acc
    });
    assert!(acc.is_finite());
    assert_eq!(n, 0, "planar evaluation allocated {n} times");

    let a = [
        Quat::new(1.0, 0.0, 0.0, 0.0),
        Quat::new(0.8, 0.2, 0.1, 0.0),
        Quat::new(0.5, 0.0, 0.3, 0.2),
    ];
    let sc = SpatialPhQuintic::<f64>::from_preimage(Vec3::new(0.0, 0.0, 0.0), a).unwrap();
    let (acc, n) = count(|| {
        let mut acc = 0.0;
        for i in 0..1000 {
            let t = i as f64 / 999.0;
            acc += sc.point(t).z + sc.deriv2(t).x + sc.deriv3(t).y + sc.torsion(t) + sc.erf(t)[1].z;
        }
        acc
    });
    assert!(acc.is_finite());
    assert_eq!(n, 0, "spatial evaluation allocated {n} times");
}

#[cfg(feature = "feedrate")]
#[test]
fn m02_interpolation_does_not_allocate() {
    use pythagorean_hodograph::feedrate::*;
    let c = planar_from_w(PLANAR_CURVES[1].w);
    let lim = Limits::new(150.0, [120.0, 120.0], [2000.0, 1500.0]);
    let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    let mut it = Interpolator::new(&c, &prof, 1e-3).unwrap();
    let (cnt, n) = count(|| {
        let mut cnt = 0u64;
        for s in it.by_ref() {
            cnt += 1;
            assert!(s.point[0].is_finite());
        }
        for i in 0..1000 {
            let st = prof.state_at(prof.duration() * i as f64 / 999.0);
            assert!(st.speed >= 0.0);
        }
        cnt
    });
    assert!(cnt > 900);
    assert_eq!(n, 0, "interpolation allocated {n} times");
}
