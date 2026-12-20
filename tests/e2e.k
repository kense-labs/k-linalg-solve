import std;
import math;
import linalg_solve from "..";

fn main() {
    let a = [3.0, 2.0, -1.0, 2.0, -2.0, 4.0, -1.0, 0.5, -1.0];
    let b = [1.0, -2.0, 0.0];
    let r = linalg_solve::solve_linear(a[..], b[..], 3);
    assert(r.ok && r.max_error < 1.0e-10);
    assert(abs(r.solution[0] - 1.0) < 1.0e-10 && abs(r.solution[1] + 2.0) < 1.0e-10 && abs(r.solution[2] + 2.0) < 1.0e-10);

    let zero_row = [0.0, 0.0, 1.0, 2.0];
    let b2 = [1.0, 2.0];
    let bad = linalg_solve::solve_linear(zero_row[..], b2[..], 2);
    assert(!bad.ok && bad.rc == 3);
    assert(linalg_solve::solve_diagnostic(bad.rc) == "singular or zero-scale row");

    let a1 = [4.0];
    let b1 = [12.0];
    let r1 = linalg_solve::solve_linear(a1[..], b1[..], 1);
    assert(r1.ok && abs(r1.solution[0] - 3.0) < 1.0e-12);
    print("E2E OK");
}
