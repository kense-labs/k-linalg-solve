namespace linalg_solve;

import std;
import math;
import .internal.linalg_solve_core;

struct LinearResult {
    ok:        bool   = false,
    rc:        i64    = 0,
    n:         i64    = 0,
    solution:  f64[6] = [0.0; 6],
    max_error: f64    = 0.0,
}

inline fn solve_diagnostic(rc: i64) -> const u8[:] {
    if rc == 0 { return "ok"; }
    if rc == 1 { return "invalid dimension"; }
    if rc == 2 { return "buffer length mismatch"; }
    return "singular or zero-scale row";
}

inline fn solve_linear(a: const f64[:], b: const f64[:], n: i64) -> LinearResult {
    if n < 1 || n > 6 {
        return LinearResult { ok: false, rc: 1, .. };
    }
    if a.len != n * n || b.len != n {
        return LinearResult { ok: false, rc: 2, .. };
    }
    var am:    f64[64] = [0.0; 64];
    var m:     f64[64] = [0.0; 64];
    var rhs:   f64[8]  = [0.0; 8];
    var scale: f64[8]  = [0.0; 8];
    for idx in 0..a.len { let v = a[idx]; am[idx & 63] = v; m[idx & 63] = v; }
    for i in 0..n {
        scale[i] = linalg_solve_core::row_scale(a, n, i);
        if scale[i] < 1.0e-12 {
            return LinearResult { ok: false, rc: 3, .. };
        }
        rhs[i] = b[i];
    }
    for k in 0..n {
        let kn = k * n;
        var piv = k;
        var best = abs(m[(kn + k) & 63]) / scale[k];
        for i in (k + 1)..n {
            let ratio = abs(m[(i * n + k) & 63]) / scale[i];
            if ratio > best {
                best = ratio;
                piv = i;
            }
        }
        let pn = piv * n;
        if abs(m[(pn + k) & 63]) < 1.0e-12 {
            return LinearResult { ok: false, rc: 3, .. };
        }
        if piv != k {
            for j in k..n {
                let t = m[(kn + j) & 63];
                m[(kn + j) & 63] = m[(pn + j) & 63];
                m[(pn + j) & 63] = t;
            }
            let tb = rhs[k]; rhs[k] = rhs[piv & 7]; rhs[piv & 7] = tb;
            let ts = scale[k]; scale[k] = scale[piv & 7]; scale[piv & 7] = ts;
        }
        let mkk = m[(kn + k) & 63];
        for i in (k + 1)..n {
            let in_off = i * n;
            let f = m[(in_off + k) & 63] / mkk;
            for j in (k + 1)..n { m[(in_off + j) & 63] -= f * m[(kn + j) & 63]; }
            rhs[i] -= f * rhs[k];
        }
    }
    var sol: f64[8] = [0.0; 8];
    var i = n - 1;
    while i >= 0 {
        let in_off = i * n;
        var s = rhs[i & 7];
        for j in (i + 1)..n { s -= m[(in_off + j) & 63] * sol[j & 7]; }
        sol[i & 7] = s / m[(in_off + i) & 63];
        i -= 1;
    }
    var out = LinearResult { ok: true, rc: 0, n: n, .. };
    for r in 0..n { out.solution[r] = sol[r]; }
    var err = 0.0;
    for r in 0..n {
        let rn = r * n;
        var acc = 0.0;
        for c in 0..n { acc += am[(rn + c) & 63] * sol[c]; }
        let d = abs(acc - b[r]);
        if d > err { err = d; }
    }
    out.max_error = err;
    return out;
}
