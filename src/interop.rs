//! Interop with current vector libraries (0.2, decision D4).
//!
//! - `glam-034`: `From`/`Into` between this crate's [`Vec2`], [`Vec3`],
//!   [`Quat`] and glam 0.34's `Vec2`/`Vec3`/`Quat` (`f32`) and
//!   `DVec2`/`DVec3`/`DQuat` (`f64`). glam 0.34 needs Rust 1.85; the
//!   crate's own MSRV stays 1.81 with this feature off.
//! - `mint`: `From`/`Into` with `mint::Vector2<S>`, `mint::Vector3<S>`
//!   and `mint::Quaternion<S>` for any `S: Field` (spec §8).
//!
//! The frozen `compat` module (glam 0.24) is unchanged.
//!
//! Quaternion convention: this crate stores `(w, x, y, z)` scalar
//! first; glam and mint store the vector part first with `w`/`s`
//! separate. Conversions map component names, never positions.

#[allow(unused_imports)]
use crate::geom::{Quat, Vec2, Vec3};
#[allow(unused_imports)]
use crate::scalar::Field;

#[cfg(feature = "glam-034")]
mod glam034_impls {
    use super::*;
    use glam034 as g;

    macro_rules! conv {
        ($ours:ident<$s:ty>, $theirs:ty, [$($f:ident),*]) => {
            impl From<$ours<$s>> for $theirs {
                fn from(v: $ours<$s>) -> Self { <$theirs>::new($(v.$f),*) }
            }
            impl From<$theirs> for $ours<$s> {
                fn from(v: $theirs) -> Self { $ours::new($(v.$f),*) }
            }
        };
    }
    conv!(Vec2<f32>, g::Vec2, [x, y]);
    conv!(Vec2<f64>, g::DVec2, [x, y]);
    conv!(Vec3<f32>, g::Vec3, [x, y, z]);
    conv!(Vec3<f64>, g::DVec3, [x, y, z]);

    impl From<Quat<f32>> for g::Quat {
        fn from(q: Quat<f32>) -> Self {
            g::Quat::from_xyzw(q.x, q.y, q.z, q.w)
        }
    }
    impl From<g::Quat> for Quat<f32> {
        fn from(q: g::Quat) -> Self {
            Quat::new(q.w, q.x, q.y, q.z)
        }
    }
    impl From<Quat<f64>> for g::DQuat {
        fn from(q: Quat<f64>) -> Self {
            g::DQuat::from_xyzw(q.x, q.y, q.z, q.w)
        }
    }
    impl From<g::DQuat> for Quat<f64> {
        fn from(q: g::DQuat) -> Self {
            Quat::new(q.w, q.x, q.y, q.z)
        }
    }
}

#[cfg(feature = "mint")]
mod mint_impls {
    use super::*;

    impl<S: Field> From<Vec2<S>> for mint::Vector2<S> {
        fn from(v: Vec2<S>) -> Self {
            mint::Vector2 { x: v.x, y: v.y }
        }
    }
    impl<S: Field> From<mint::Vector2<S>> for Vec2<S> {
        fn from(v: mint::Vector2<S>) -> Self {
            Vec2::new(v.x, v.y)
        }
    }
    impl<S: Field> From<Vec3<S>> for mint::Vector3<S> {
        fn from(v: Vec3<S>) -> Self {
            mint::Vector3 {
                x: v.x,
                y: v.y,
                z: v.z,
            }
        }
    }
    impl<S: Field> From<mint::Vector3<S>> for Vec3<S> {
        fn from(v: mint::Vector3<S>) -> Self {
            Vec3::new(v.x, v.y, v.z)
        }
    }
    impl<S: Field> From<Quat<S>> for mint::Quaternion<S> {
        fn from(q: Quat<S>) -> Self {
            mint::Quaternion {
                v: mint::Vector3 {
                    x: q.x,
                    y: q.y,
                    z: q.z,
                },
                s: q.w,
            }
        }
    }
    impl<S: Field> From<mint::Quaternion<S>> for Quat<S> {
        fn from(q: mint::Quaternion<S>) -> Self {
            Quat::new(q.s, q.v.x, q.v.y, q.v.z)
        }
    }
}
