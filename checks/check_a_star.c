/* Check 2 of the only computed number in PROOF.md, independent of check 1.
 *
 * A* solves A = 4 cos(A/2).  Here the cosine is not expanded.  Put x = A/8 and
 * use cos 2y = 2 cos^2 y - 1 twice:  cos(A/2) = 2 (2 c^2 - 1)^2 - 1, c = cos(A/8),
 * with the elementary bounds  1 - x^2/2 + x^4/24 - x^6/720 <= cos x
 *                                <= 1 - x^2/2 + x^4/24   (all real x).
 * Everything is integer arithmetic: numbers are multiples of 10^-15 in __int128,
 * divisions are rounded down or up explicitly.
 *
 * cc -O2 -o check_a_star check_a_star.c && ./check_a_star
 */
#include <stdio.h>
__extension__ typedef __int128 I;
static const I S = (I)1000000000000000LL;            /* 10^15 */
static I dn(I a, I b) { I q = a / b; return (a % b != 0 && ((a < 0) != (b < 0))) ? q - 1 : q; }
static I up(I a, I b) { return -dn(-a, b); }

/* bounds of cos(A/2) for A = a/10^4 (0 < A < 3) */
static void half_cos(I a, I *lo, I *hi) {
    /* x = A/8 = a/80000; x2 = x^2 as enclosed fixed-point number */
    I num = a * a, den = (I)80000 * 80000;
    I x2l = dn(num * S, den), x2h = up(num * S, den);
    I x4l = dn(x2l * x2l, S), x4h = up(x2h * x2h, S);
    I x6h = up(x4h * x2h, S);
    I cl = S - up(x2h, 2) + dn(x4l, 24) - up(x6h, 720);
    I ch = S - dn(x2l, 2) + up(x4h, 24);
    for (int k = 0; k < 2; k++) {                    /* c -> 2c^2 - 1, c > 0 */
        cl = 2 * dn(cl * cl, S) - S;
        ch = 2 * up(ch * ch, S) - S;
        if (cl <= 0) { *lo = -S; *hi = S; return; }
    }
    *lo = cl; *hi = ch;
}

int main(void) {
    I lo, hi, h2; int ok = 1;
    I a = 20597, b = 20598, unit = S / 10000;
    half_cos(a, &lo, &h2); I fa = 4 * lo - a * unit;  /* must be > 0 */
    half_cos(b, &h2, &hi); I fb = 4 * hi - b * unit;  /* must be < 0 */
    printf("4cos(A/2)-A at 2.0597 >= %.3e\n", (double)fa / 1e15);
    printf("4cos(A/2)-A at 2.0598 <= %.3e\n", (double)fb / 1e15);
    ok = fa > 0 && fb < 0 && a * a > (I)3 * 100000000;
    puts(ok ? "PASS" : "FAIL");
    return !ok;
}
