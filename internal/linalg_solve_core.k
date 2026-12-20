namespace linalg_solve_core;

import std;
import math;

fn row_scale(a: const f64[:], n: i64, row: i64) -> f64 {
    var mx = 0.0;
    for j in 0..n {
        let v = abs(a[row * n + j]);
        if v > mx { mx = v; }
    }
    return mx;
}
