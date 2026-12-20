import std;
import math;
import linalg_solve from "..";

fn law(index: i64, expected: bool, actual: bool, post: bool) {
    print(index, " ", if expected { 1 } else { 0 }, " ", if actual { 1 } else { 0 }, " ", if post { 1 } else { 0 });
}

fn main() {
    var idx: i64 = 0;
    let ns = [0, 1, 2, 6];
    for ni in 0..4 {
        let n = ns[ni];
        for singular in 0..2 {
            for rhs_v in 1..4 {
                let nn = if n < 1 { 1 } else { n };
                var a: f64[>..] = [];
                var b: f64[>..] = [];
                for r in 0..nn {
                    for c in 0..nn {
                        if r == c {
                            a.push(if singular == 1 && r == 0 { 0.0 } else { 2.0 });
                        } else {
                            a.push(0.0);
                        }
                    }
                    b.push((rhs_v * 2) * 1.0);
                }
                let res = linalg_solve::solve_linear(a[..], b[..], n);
                let exp = n >= 1 && n <= 6 && singular == 0;
                let post = if exp {
                    res.rc == 0 && res.max_error < 1.0e-10 && abs(res.solution[0] - (rhs_v * 1.0)) < 1.0e-10
                } else {
                    res.rc > 0
                };
                law(idx, exp, res.ok, post);
                idx += 1;
            }
        }
    }
}
