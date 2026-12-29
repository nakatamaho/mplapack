/*
 * Copyright (c) 2026
 *      Nakata, Maho
 *      All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 * 1. Redistributions of source code must retain the above copyright
 *    notice, this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE AUTHOR AND CONTRIBUTORS ``AS IS'' AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHOR OR CONTRIBUTORS BE LIABLE
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS
 * OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
 * HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
 * OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF
 * SUCH DAMAGE.
 *
 */

// fr<PB> and fc<PB>: stand-ins for mpfr_class and mpc_class of precision PB
// whose operators give the values of the MPFR/MPC operations of the
// libraries' expressions bit for bit (round to nearest, MPC_RNDNN),
// signed zeros included:
//   fr  +, -, *, / (mpfr_add, mpfr_sub, mpfr_mul, mpfr_div), unary -, abs,
//       sqrt, comparisons;
//   fc  +, - (per part), * (mpc_mul: correctly rounded parts; the zero rules
//       of its mul_real / mul_imag paths), conj, real(), imag(); / and abs
//       by mpc_div and mpc_abs themselves; a real operand is (x, +0)
//       (mpc_set_fr), as in the mpc_class expressions.
// Arithmetic on cu_freal<PB> (../lgpl/R*_host.h, LGPL-3.0-or-later) with
// unbounded exponents: a nonzero result outside [emin, emax] of
// mplapack_freal_tls (Rfreal_state.h) -- where MPFR overflows or underflows
// -- is reported, and the call that made it is run by MPFR instead.
//
// The includer defines MPFREAL_NS (its own namespace) and has included
// ../lgpl/Rfreal_host.h, Rfround_host.h and Rfcomplex_host.h.

#include <cmath>
#include <gmp.h>
#include <mpc.h>
#include <mpfr.h>
#include "Rfreal_state.h"

#if defined(__GNUC__) || defined(__clang__)
#define MPLAPACK_FREAL_NOINLINE __attribute__((noinline))
#else
#define MPLAPACK_FREAL_NOINLINE
#endif

namespace MPFREAL_NS {

template <int PB> struct fr {
    typedef cu_freal<PB> F;
    F v; // a zero is v.is_zero() with its sign in v.sign
    fr() { v.set_zero(); }
    fr(double d)
    {
        if (d == 0.0) {
            v.set_zero();
            v.sign = std::signbit(d) ? -1 : 1;
        } else
            v = F::from_double(d);
    }
    fr &operator=(double d) { return *this = fr(d); }
    bool is_zero() const { return v.is_zero(); }
    fr &operator+=(const fr &b);
    fr &operator-=(const fr &b);
    fr &operator*=(const fr &b);
    fr &operator/=(const fr &b);
};

template <int PB> inline void fr_check(const fr<PB> &r)
{
    if (!r.v.is_zero() && (r.v.exp > mplapack_freal_tls.emax || r.v.exp < mplapack_freal_tls.emin))
        mplapack_freal_fail();
}
template <int PB> inline fr<PB> fr_zero(int sign)
{
    fr<PB> r;
    r.v.sign = sign;
    return r;
}

template <int PB> MPLAPACK_FREAL_NOINLINE fr<PB> fr_mul(const fr<PB> &a, const fr<PB> &b)
{
    if (a.is_zero() || b.is_zero())
        return fr_zero<PB>(a.v.sign * b.v.sign);
    fr<PB> r;
    r.v = cu_fmul<PB>(a.v, b.v);
    fr_check(r);
    return r;
}
// a + s b, s = +1 or -1 (a sum of two zeros is -0 only if both are -0)
template <int PB> MPLAPACK_FREAL_NOINLINE fr<PB> fr_addsub(const fr<PB> &a, const fr<PB> &b, int s)
{
    if (b.is_zero()) {
        if (a.is_zero())
            return fr_zero<PB>((a.v.sign < 0 && s * b.v.sign < 0) ? -1 : 1);
        return a;
    }
    fr<PB> r;
    if (a.is_zero()) {
        r = b;
        r.v.sign *= s;
        return r;
    }
    if (s > 0)
        r.v = cu_fadd<PB>(a.v, b.v);
    else
        r.v = cu_fsub<PB>(a.v, b.v);
    fr_check(r); // an exact zero is +0, as MPFR's
    return r;
}
// Host only. Work on unsigned integer significands, independent of MPFR's
// flags and exponent limits. Copy limbs by value: cu_limb and mp_limb_t
// need not be the same C++ type.
template <int PB> inline void fr_round_integer(fr<PB> &r, mp_limb_t *q, bool up)
{
    constexpr int n = PB / 64;
    static_assert(GMP_NUMB_BITS == 64 && PB % 64 == 0, "whole 64-bit limbs required");
    if (up && mpn_add_1(q, q, n, 1)) {
        q[n - 1] = mp_limb_t(1) << 63;
        ++r.v.exp;
    }
    for (int i = 0; i < n; ++i)
        r.v.m[i] = q[i];
}

template <int PB> MPLAPACK_FREAL_NOINLINE fr<PB> fr_div(const fr<PB> &a, const fr<PB> &b)
{
    if (b.is_zero()) { // MPFR: inf or nan
        mplapack_freal_fail();
        return fr<PB>();
    }
    if (a.is_zero())
        return fr_zero<PB>(a.v.sign * b.v.sign);
    fr<PB> r;
    constexpr int n = PB / 64;
    mp_limb_t num[2 * n] = {}, den[n], q[n + 1], rem[n];
    for (int i = 0; i < n; ++i) {
        num[n + i] = a.v.m[i];
        den[i] = b.v.m[i];
    }
    // floor(2^PB A/B) has PB or PB+1 bits. In the latter case
    // the discarded bit is the guard bit and the remainder is sticky.
    mpn_tdiv_qr(q, rem, 0, num, 2 * n, den, n);
    r.v.sign = a.v.sign * b.v.sign;
    r.v.exp = a.v.exp - b.v.exp + long(q[n]);
    bool up;
    if (q[n]) {
        bool guard = q[0] & 1;
        mpn_rshift(q, q, n + 1, 1);
        up = guard && ((q[0] & 1) || !mpn_zero_p(rem, n));
    } else {
        int cmp = mpn_lshift(rem, rem, n, 1) ? 1 : mpn_cmp(rem, den, n);
        up = cmp > 0 || (cmp == 0 && (q[0] & 1));
    }
    fr_round_integer(r, q, up);
    fr_check(r);
    return r;
}
template <int PB> MPLAPACK_FREAL_NOINLINE fr<PB> fr_sqrt(const fr<PB> &a)
{
    if (a.is_zero()) // mpfr_sqrt(-0) = -0
        return a;
    fr<PB> r;
    if (a.v.sign < 0) {
        mplapack_freal_fail();
        return fr<PB>();
    }
    constexpr int n = PB / 64;
    mp_limb_t num[2 * n] = {}, q[n], rem[2 * n];
    for (int i = 0; i < n; ++i)
        num[n + i] = a.v.m[i];
    // sqrt(A * 2^(PB - odd)) has PB bits; exponent ceil(exp/2).
    bool odd = a.v.exp % 2 != 0;
    if (odd)
        mpn_rshift(num, num, 2 * n, 1);
    r.v.exp = a.v.exp / 2 + (odd && a.v.exp > 0);
    mp_size_t size = mpn_sqrtrem(q, rem, num, 2 * n);
    // (q + 1/2)^2 = q^2 + q + 1/4: integer remainder, no tie.
    fr_round_integer(r, q, size > n || (size == n && mpn_cmp(rem, q, n) > 0));
    fr_check(r);
    return r;
}

template <int PB> inline fr<PB> operator*(const fr<PB> &a, const fr<PB> &b) { return fr_mul(a, b); }
template <int PB> inline fr<PB> operator+(const fr<PB> &a, const fr<PB> &b) { return fr_addsub(a, b, 1); }
template <int PB> inline fr<PB> operator-(const fr<PB> &a, const fr<PB> &b) { return fr_addsub(a, b, -1); }
template <int PB> inline fr<PB> operator/(const fr<PB> &a, const fr<PB> &b) { return fr_div(a, b); }
template <int PB> inline fr<PB> operator-(const fr<PB> &a)
{
    fr<PB> r = a;
    r.v.sign = -r.v.sign;
    return r;
}
template <int PB> inline fr<PB> operator+(const fr<PB> &a) { return a; }
template <int PB> inline fr<PB> abs(const fr<PB> &a)
{
    fr<PB> r = a;
    r.v.sign = 1;
    return r;
}
template <int PB> inline fr<PB> sqrt(const fr<PB> &a) { return fr_sqrt(a); }
template <int PB> inline fr<PB> &fr<PB>::operator+=(const fr<PB> &b) { return *this = *this + b; }
template <int PB> inline fr<PB> &fr<PB>::operator-=(const fr<PB> &b) { return *this = *this - b; }
template <int PB> inline fr<PB> &fr<PB>::operator*=(const fr<PB> &b) { return *this = *this * b; }
template <int PB> inline fr<PB> &fr<PB>::operator/=(const fr<PB> &b) { return *this = *this / b; }

// comparisons (no NaN here; -0 == +0)
template <int PB> inline int fr_cmp(const fr<PB> &a, const fr<PB> &b)
{
    if (a.is_zero() && b.is_zero())
        return 0;
    return cu_cmp<PB>(a.v, b.v);
}
template <int PB> inline bool operator==(const fr<PB> &a, const fr<PB> &b)
{
    if (a.is_zero() || b.is_zero())
        return a.is_zero() && b.is_zero();
    if (a.v.sign != b.v.sign || a.v.exp != b.v.exp)
        return false;
    for (int i = 0; i < cu_freal<PB>::N; i++)
        if (a.v.m[i] != b.v.m[i])
            return false;
    return true;
}
template <int PB> inline bool operator!=(const fr<PB> &a, const fr<PB> &b) { return !(a == b); }
template <int PB> inline bool operator<(const fr<PB> &a, const fr<PB> &b) { return fr_cmp(a, b) < 0; }
template <int PB> inline bool operator>(const fr<PB> &a, const fr<PB> &b) { return fr_cmp(a, b) > 0; }
template <int PB> inline bool operator<=(const fr<PB> &a, const fr<PB> &b) { return fr_cmp(a, b) <= 0; }
template <int PB> inline bool operator>=(const fr<PB> &a, const fr<PB> &b) { return fr_cmp(a, b) >= 0; }
template <int PB> inline bool operator==(const fr<PB> &a, double b) { return b == 0.0 ? a.is_zero() : a == fr<PB>(b); }
template <int PB> inline bool operator!=(const fr<PB> &a, double b) { return !(a == b); }

template <int PB> inline fr<PB> pow2(const fr<PB> &a) { return a * a; }
// MPLAPACK's MPFR sign uses a comparison, so -0 in b counts as positive.
template <int PB> inline fr<PB> sign(const fr<PB> &a, const fr<PB> &b)
{
    return !b.is_zero() && b.v.sign < 0 ? -abs(a) : abs(a);
}
// MPFR min/max order the two signed zeros; the 3-argument MPLAPACK
// overload instead uses comparisons and keeps the first operand on ties.
template <int PB> inline fr<PB> min(const fr<PB> &a, const fr<PB> &b)
{
    return b < a || (a.is_zero() && b.is_zero() && b.v.sign < 0) ? b : a;
}
template <int PB> inline fr<PB> max(const fr<PB> &a, const fr<PB> &b)
{
    return a < b || (a.is_zero() && b.is_zero() && b.v.sign > 0) ? b : a;
}
template <int PB> inline fr<PB> max(const fr<PB> &a, const fr<PB> &b, const fr<PB> &c)
{
    const auto &r = a < b ? b : a;
    return r < c ? c : r;
}
template <int PB> inline fr<PB> operator/(const fr<PB> &a, int b) { return a / fr<PB>(b); }
template <int PB> inline fr<PB> operator*(int a, const fr<PB> &b) { return fr<PB>(a) * b; }

template <int PB> struct fc {
    fr<PB> re, im;
    fc() {}
    fc(double r) : re(r), im() {}
    fc(double r, double i) : re(r), im(i) {}
    fc(const fr<PB> &r) : re(r), im() {}
    fc(const fr<PB> &r, const fr<PB> &i) : re(r), im(i) {}
    fc &operator=(const fr<PB> &r)
    {
        re = r;
        im = fr<PB>();
        return *this;
    }
    fc &operator=(double r) { return *this = fc(r); }
    const fr<PB> &real() const { return re; }
    const fr<PB> &imag() const { return im; }
    fc &operator+=(const fc &b);
    fc &operator-=(const fc &b);
    fc &operator*=(const fc &b);
    fc &operator/=(const fc &b);
};

// p q - r s (sign = -1) or p q + r s (sign = +1), rounded once, with the
// zero rules of the exact formula: the products with a zero factor are
// signed zeros, a nonzero product is rounded alone.
template <int PB> inline fr<PB> fc_part(const fr<PB> &p, const fr<PB> &q, const fr<PB> &r, const fr<PB> &s, int sign)
{
    const bool z1 = p.is_zero() || q.is_zero(), z2 = r.is_zero() || s.is_zero();
    if (z1 && z2) {
        const int s1 = p.v.sign * q.v.sign, s2 = sign * r.v.sign * s.v.sign;
        return fr_zero<PB>((s1 < 0 && s2 < 0) ? -1 : 1);
    }
    if (z2)
        return fr_mul(p, q);
    if (z1) {
        fr<PB> t = fr_mul(r, s);
        t.v.sign *= sign;
        return t;
    }
    fr<PB> t;
    t.v = sign < 0 ? cu_fmms<PB>(p.v, q.v, r.v, s.v) : cu_fmma<PB>(p.v, q.v, r.v, s.v);
    fr_check(t);
    return t;
}
template <int PB> MPLAPACK_FREAL_NOINLINE fc<PB> fc_mul(const fc<PB> &a, const fc<PB> &b)
{
    fc<PB> z;
    if (!a.re.is_zero() && !a.im.is_zero() && !b.re.is_zero() && !b.im.is_zero()) {
        cu_fcomplex<PB> x(a.re.v, a.im.v), y(b.re.v, b.im.v), w = cu_cmul<PB>(x, y);
        z.re.v = w.re, z.im.v = w.im;
        fr_check(z.re), fr_check(z.im);
        return z;
    }
    z.re = fc_part(a.re, b.re, a.im, b.im, -1);
    z.im = fc_part(a.re, b.im, a.im, b.re, 1);
    return z;
}
template <int PB> inline fc<PB> operator+(const fc<PB> &a, const fc<PB> &b) { return fc<PB>(a.re + b.re, a.im + b.im); }
template <int PB> inline fc<PB> operator-(const fc<PB> &a, const fc<PB> &b) { return fc<PB>(a.re - b.re, a.im - b.im); }
template <int PB> inline fc<PB> operator*(const fc<PB> &a, const fc<PB> &b) { return fc_mul(a, b); }
// MPC itself for the complex division and the modulus (correctly rounded;
// rare in the BLAS and LAPACK code: diagonal elements, pivots)
template <int PB> inline void fr_to_mpfr(mpfr_ptr x, const fr<PB> &f)
{
    if (f.is_zero()) {
        mpfr_set_zero(x, f.v.sign);
        return;
    }
    mpfr_set_ui(x, 1, MPFR_RNDN); // a regular number to overwrite
    for (int i = 0; i < cu_freal<PB>::N; i++)
        x->_mpfr_d[i] = f.v.m[i];
    x->_mpfr_exp = f.v.exp;
    x->_mpfr_sign = f.v.sign;
}
template <int PB> inline fr<PB> fr_from_mpfr(mpfr_srcptr x)
{
    fr<PB> f;
    if (mpfr_zero_p(x)) {
        f.v.sign = mpfr_signbit(x) ? -1 : 1;
        return f;
    }
    if (!mpfr_regular_p(x)) {
        mplapack_freal_fail();
        return f;
    }
    f.v.sign = mpfr_sgn(x) < 0 ? -1 : 1;
    f.v.exp = mpfr_get_exp(x);
    for (int i = 0; i < cu_freal<PB>::N; i++)
        f.v.m[i] = x->_mpfr_d[i];
    fr_check(f);
    return f;
}
template <int PB> MPLAPACK_FREAL_NOINLINE fc<PB> fc_div(const fc<PB> &a, const fc<PB> &b)
{
    mpc_t x, y, z;
    mpc_init2(x, PB), mpc_init2(y, PB), mpc_init2(z, PB);
    fr_to_mpfr(mpc_realref(x), a.re), fr_to_mpfr(mpc_imagref(x), a.im);
    fr_to_mpfr(mpc_realref(y), b.re), fr_to_mpfr(mpc_imagref(y), b.im);
    mpc_div(z, x, y, MPC_RNDNN);
    fc<PB> r(fr_from_mpfr<PB>(mpc_realref(z)), fr_from_mpfr<PB>(mpc_imagref(z)));
    mpc_clear(x), mpc_clear(y), mpc_clear(z);
    return r;
}
template <int PB> MPLAPACK_FREAL_NOINLINE fr<PB> abs(const fc<PB> &a)
{
    mpc_t x;
    mpfr_t r;
    mpc_init2(x, PB);
    mpfr_init2(r, PB);
    fr_to_mpfr(mpc_realref(x), a.re), fr_to_mpfr(mpc_imagref(x), a.im);
    mpc_abs(r, x, MPFR_RNDN);
    const fr<PB> f = fr_from_mpfr<PB>(r);
    mpc_clear(x), mpfr_clear(r);
    return f;
}
template <int PB> inline fc<PB> operator/(const fc<PB> &a, const fc<PB> &b) { return fc_div(a, b); }
template <int PB> inline fc<PB> operator-(const fc<PB> &a) { return fc<PB>(-a.re, -a.im); }
template <int PB> inline fc<PB> operator+(const fc<PB> &a) { return a; }
template <int PB> inline fc<PB> conj(const fc<PB> &a) { return fc<PB>(a.re, -a.im); }
template <int PB> inline fr<PB> real(const fc<PB> &a) { return a.re; }
template <int PB> inline fr<PB> imag(const fc<PB> &a) { return a.im; }
// a real operand in a complex expression is (x, +0)
template <int PB> inline fc<PB> operator+(const fr<PB> &a, const fc<PB> &b) { return fc<PB>(a) + b; }
template <int PB> inline fc<PB> operator+(const fc<PB> &a, const fr<PB> &b) { return a + fc<PB>(b); }
template <int PB> inline fc<PB> operator-(const fr<PB> &a, const fc<PB> &b) { return fc<PB>(a) - b; }
template <int PB> inline fc<PB> operator-(const fc<PB> &a, const fr<PB> &b) { return a - fc<PB>(b); }
template <int PB> inline fc<PB> operator*(const fr<PB> &a, const fc<PB> &b) { return fc<PB>(a) * b; }
template <int PB> inline fc<PB> operator*(const fc<PB> &a, const fr<PB> &b) { return a * fc<PB>(b); }
template <int PB> inline fc<PB> operator/(const fc<PB> &a, const fr<PB> &b) { return a / fc<PB>(b); }
template <int PB> inline fc<PB> &fc<PB>::operator+=(const fc<PB> &b) { return *this = *this + b; }
template <int PB> inline fc<PB> &fc<PB>::operator-=(const fc<PB> &b) { return *this = *this - b; }
template <int PB> inline fc<PB> &fc<PB>::operator*=(const fc<PB> &b) { return *this = *this * b; }
template <int PB> inline fc<PB> &fc<PB>::operator/=(const fc<PB> &b) { return *this = *this / b; }
template <int PB> inline bool operator==(const fc<PB> &a, const fc<PB> &b) { return a.re == b.re && a.im == b.im; }
template <int PB> inline bool operator!=(const fc<PB> &a, const fc<PB> &b) { return !(a == b); }

} // namespace MPFREAL_NS
