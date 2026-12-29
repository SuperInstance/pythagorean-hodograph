//! Acceptance suite: glam 0.34 and mint interop (spec §8).
//! LOCKED: do not edit.
#![cfg(any(feature = "mint", feature = "glam-034"))]

use pythagorean_hodograph::*;

#[cfg(feature = "mint")]
#[test]
fn i01_mint_round_trips() {
    let v = Vec2::new(1.5f64, -2.0);
    let m: mint::Vector2<f64> = v.into();
    assert_eq!((m.x, m.y), (1.5, -2.0));
    assert_eq!(Vec2::from(m), v);
    let v3 = Vec3::new(1.0f32, 2.0, 3.0);
    let m3: mint::Vector3<f32> = v3.into();
    assert_eq!(Vec3::from(m3), v3);
    let q = Quat::new(0.5f64, 0.1, 0.2, 0.3);
    let mq: mint::Quaternion<f64> = q.into();
    assert_eq!((mq.s, mq.v.x, mq.v.y, mq.v.z), (0.5, 0.1, 0.2, 0.3));
    assert_eq!(Quat::from(mq), q);
}

#[cfg(feature = "glam-034")]
#[test]
fn i02_glam_034_round_trips() {
    let v = Vec3::new(1.0f32, -2.0, 0.25);
    let g: glam034::Vec3 = v.into();
    assert_eq!((g.x, g.y, g.z), (1.0, -2.0, 0.25));
    assert_eq!(Vec3::from(g), v);
    let d = Vec2::new(3.0f64, 4.0);
    let gd: glam034::DVec2 = d.into();
    assert_eq!(Vec2::from(gd), d);
    // Component names, not positions: glam stores w last.
    let q = Quat::new(0.9f32, 0.1, 0.2, 0.3);
    let gq: glam034::Quat = q.into();
    assert_eq!((gq.w, gq.x, gq.y, gq.z), (0.9, 0.1, 0.2, 0.3));
    assert_eq!(Quat::from(gq), q);
    // The Hopf map agrees with glam's rotation for a unit quaternion.
    let n = (0.9f64 * 0.9 + 0.01 + 0.04 + 0.09).sqrt();
    let u = Quat::new(0.9 / n, 0.1 / n, 0.2 / n, 0.3 / n);
    let ours = u.hopf_i();
    let theirs = glam034::DQuat::from(u) * glam034::DVec3::X;
    assert!(
        (ours.x - theirs.x).abs() < 1e-14
            && (ours.y - theirs.y).abs() < 1e-14
            && (ours.z - theirs.z).abs() < 1e-14
    );
}
