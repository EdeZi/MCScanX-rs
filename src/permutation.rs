//! Exact port of MCScanX `permutation.cc` (Wang et al. 2006 / Haibao Tang 2008).

use std::f64::consts::PI;

#[inline]
fn fact(mut x: i32) -> f64 {
    let mut ans = 1.0_f64;
    while x > 1 {
        ans *= x as f64;
        x -= 1;
    }
    ans
}

/// Natural log of `x!` using exact factorial for `x < 12` and Knuth's Stirling series for `x >= 12`.
#[inline]
pub fn ln_fact(x: i32) -> f64 {
    if x < 12 {
        fact(x).ln()
    } else {
        let dx = x as f64;
        let invx = 1.0 / dx;
        let invx2 = invx * invx;
        let invx3 = invx2 * invx;
        let invx5 = invx3 * invx2;
        let invx7 = invx5 * invx2;

        let mut sum = ((dx + 0.5) * dx.ln()) - dx;
        sum += (2.0 * PI).ln() / 2.0;
        sum += invx / 12.0 - invx3 / 360.0;
        sum += invx5 / 1260.0 - invx7 / 1680.0;
        sum
    }
}

/// Natural log of permutation number `P(n, r) = n! / (n - r)!`.
#[inline]
pub fn ln_perm(n: i32, r: i32) -> f64 {
    if r > n || r <= 0 {
        return 0.0;
    }
    ln_fact(n) - ln_fact(n - r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ln_perm_small_and_large() {
        // P(5, 3) = 60
        assert!((ln_perm(5, 3).exp() - 60.0).abs() < 1e-10);
        // P(20, 5) = 20*19*18*17*16 = 1_860_480
        assert!((ln_perm(20, 5).exp() - 1_860_480.0).abs() < 1e-6);
        assert_eq!(ln_perm(3, 5), 0.0);
        assert_eq!(ln_perm(5, 0), 0.0);
    }
}
