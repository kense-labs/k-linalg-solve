namespace linalg_solve_core;

import std;
import math;

inline fn row_scale(a: const f64[:], n: i64, row: i64) -> f64 {
    var mx = 0.0;
    let base = row * n;
    for j in 0..n {
        let k = base + j;
        let v = if k >= 0 && k < a.len { abs(a[k]) } else { 0.0 };
        if v > mx { mx = v; }
    }
    return mx;
}
