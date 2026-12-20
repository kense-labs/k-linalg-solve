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

fn solve_diagnostic(rc: i64) -> const u8[:] {
    if rc == 0 { return "ok"; }
    if rc == 1 { return "invalid dimension"; }
    if rc == 2 { return "buffer length mismatch"; }
    return "singular or zero-scale row";
}

fn solve_linear(a: const f64[:], b: const f64[:], n: i64) -> LinearResult {
    if n < 1 || n > 6 {
        return LinearResult { ok: false, rc: 1, .. };
    }
    if a.len != n * n || b.len != n {
        return LinearResult { ok: false, rc: 2, .. };
    }
    var m:     f64[36] = [0.0; 36];
    var rhs:   f64[6]  = [0.0; 6];
    var scale: f64[6]  = [0.0; 6];
    for i in 0..n {
        scale[i] = linalg_solve_core::row_scale(a, n, i);
        if scale[i] < 1.0e-12 {
            return LinearResult { ok: false, rc: 3, .. };
        }
        rhs[i] = b[i];
        for j in 0..n { m[i * n + j] = a[i * n + j]; }
    }
    for k in 0..n {
        var piv = k;
        var best = abs(m[k * n + k]) / scale[k];
        for i in (k + 1)..n {
            let ratio = abs(m[i * n + k]) / scale[i];
            if ratio > best {
                best = ratio;
                piv = i;
            }
        }
        if abs(m[piv * n + k]) < 1.0e-12 {
            return LinearResult { ok: false, rc: 3, .. };
        }
        if piv != k {
            for j in k..n {
                let t = m[k * n + j];
                m[k * n + j] = m[piv * n + j];
                m[piv * n + j] = t;
            }
            let tb = rhs[k]; rhs[k] = rhs[piv]; rhs[piv] = tb;
            let ts = scale[k]; scale[k] = scale[piv]; scale[piv] = ts;
        }
        for i in (k + 1)..n {
            let f = m[i * n + k] / m[k * n + k];
            for j in (k + 1)..n { m[i * n + j] -= f * m[k * n + j]; }
            rhs[i] -= f * rhs[k];
        }
    }
    var out = LinearResult { ok: true, rc: 0, n: n, .. };
    var i = n - 1;
    while i >= 0 {
        var s = rhs[i];
        for j in (i + 1)..n { s -= m[i * n + j] * out.solution[j]; }
        out.solution[i] = s / m[i * n + i];
        i -= 1;
    }
    var err = 0.0;
    for r in 0..n {
        var acc = 0.0;
        for c in 0..n { acc += a[r * n + c] * out.solution[c]; }
        let d = abs(acc - b[r]);
        if d > err { err = d; }
    }
    out.max_error = err;
    return out;
}
