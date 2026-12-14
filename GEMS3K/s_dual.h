//-------------------------------------------------------------------
/// \file s_dual.h
/// Number type for forward-mode automatic differentiation.
/// A DualN value carries a value and N first derivatives. An activity model
/// that is written as a template on its number type can compute exact
/// derivatives with this type and plain values with double.
//
// This file is part of the GEMS3K code for thermodynamic modelling
// by Gibbs energy minimization <http://gems.web.psi.ch/GEMS3K/>
//
// GEMS3K is free software: you can redistribute it and/or modify
// it under the terms of the GNU Lesser General Public License as
// published by the Free Software Foundation, either version 3 of
// the License, or (at your option) any later version.
//-------------------------------------------------------------------

#ifndef S_DUAL_H
#define S_DUAL_H

#include <array>
#include <cmath>

namespace gems3k {

/// A value and N first derivatives. The operations apply the chain rule.
template<int N>
struct DualN
{
    double v = 0.;
    std::array<double, N> d{};

    DualN() = default;
    /// A constant: all derivatives are zero
    DualN( double a ) : v( a ) {}

    static constexpr int size() { return N; }

    DualN& operator+=( const DualN& b ) { v += b.v; for( int k = 0; k < N; k++ ) d[k] += b.d[k]; return *this; }
    DualN& operator-=( const DualN& b ) { v -= b.v; for( int k = 0; k < N; k++ ) d[k] -= b.d[k]; return *this; }
    DualN& operator*=( const DualN& b ) { *this = *this * b; return *this; }
    DualN& operator/=( const DualN& b ) { *this = *this / b; return *this; }
    DualN& operator+=( double b ) { v += b; return *this; }
    DualN& operator-=( double b ) { v -= b; return *this; }
    DualN& operator*=( double b ) { v *= b; for( int k = 0; k < N; k++ ) d[k] *= b; return *this; }
    DualN& operator/=( double b ) { v /= b; for( int k = 0; k < N; k++ ) d[k] /= b; return *this; }

    friend DualN operator-( const DualN& a ) { DualN r; r.v = -a.v; for( int k = 0; k < N; k++ ) r.d[k] = -a.d[k]; return r; }
    friend DualN operator+( const DualN& a ) { return a; }

    friend DualN operator+( const DualN& a, const DualN& b ) { DualN r( a ); r += b; return r; }
    friend DualN operator+( const DualN& a, double b ) { DualN r( a ); r.v += b; return r; }
    friend DualN operator+( double a, const DualN& b ) { DualN r( b ); r.v += a; return r; }

    friend DualN operator-( const DualN& a, const DualN& b ) { DualN r( a ); r -= b; return r; }
    friend DualN operator-( const DualN& a, double b ) { DualN r( a ); r.v -= b; return r; }
    friend DualN operator-( double a, const DualN& b ) { DualN r = -b; r.v += a; return r; }

    friend DualN operator*( const DualN& a, const DualN& b )
    {
        DualN r; r.v = a.v * b.v;
        for( int k = 0; k < N; k++ ) r.d[k] = a.d[k] * b.v + a.v * b.d[k];
        return r;
    }
    friend DualN operator*( const DualN& a, double b ) { DualN r( a ); r *= b; return r; }
    friend DualN operator*( double a, const DualN& b ) { DualN r( b ); r *= a; return r; }

    friend DualN operator/( const DualN& a, const DualN& b )
    {
        DualN r; r.v = a.v / b.v;
        const double ib = 1. / b.v;
        for( int k = 0; k < N; k++ ) r.d[k] = ( a.d[k] - r.v * b.d[k] ) * ib;
        return r;
    }
    friend DualN operator/( const DualN& a, double b ) { DualN r( a ); r /= b; return r; }
    friend DualN operator/( double a, const DualN& b )
    {
        DualN r; r.v = a / b.v;
        const double s = -r.v / b.v;
        for( int k = 0; k < N; k++ ) r.d[k] = s * b.d[k];
        return r;
    }

    // Comparisons use the value only
    friend bool operator<( const DualN& a, const DualN& b ) { return a.v < b.v; }
    friend bool operator<( const DualN& a, double b ) { return a.v < b; }
    friend bool operator<( double a, const DualN& b ) { return a < b.v; }
    friend bool operator>( const DualN& a, const DualN& b ) { return a.v > b.v; }
    friend bool operator>( const DualN& a, double b ) { return a.v > b; }
    friend bool operator>( double a, const DualN& b ) { return a > b.v; }
    friend bool operator<=( const DualN& a, const DualN& b ) { return a.v <= b.v; }
    friend bool operator<=( const DualN& a, double b ) { return a.v <= b; }
    friend bool operator<=( double a, const DualN& b ) { return a <= b.v; }
    friend bool operator>=( const DualN& a, const DualN& b ) { return a.v >= b.v; }
    friend bool operator>=( const DualN& a, double b ) { return a.v >= b; }
    friend bool operator>=( double a, const DualN& b ) { return a >= b.v; }
    friend bool operator==( const DualN& a, double b ) { return a.v == b; }
    friend bool operator!=( const DualN& a, double b ) { return a.v != b; }

    /// Applies f(a) with derivative df = f'(a)
    friend DualN chain( const DualN& a, double f, double df )
    {
        DualN r; r.v = f;
        for( int k = 0; k < N; k++ ) r.d[k] = df * a.d[k];
        return r;
    }
    friend DualN exp( const DualN& a ) { const double e = std::exp( a.v ); return chain( a, e, e ); }
    friend DualN log( const DualN& a ) { return chain( a, std::log( a.v ), 1. / a.v ); }
    friend DualN sqrt( const DualN& a ) { const double s = std::sqrt( a.v ); return chain( a, s, 0.5 / s ); }
    friend DualN pow( const DualN& a, double p )
    {
        const double f = std::pow( a.v, p );
        return chain( a, f, p * std::pow( a.v, p - 1. ) );
    }
    friend DualN fabs( const DualN& a ) { return ( a.v < 0. ) ? -a : a; }
    friend double value_of( const DualN& a ) { return a.v; }
};

/// The value of a plain number
inline double value_of( double a ) { return a; }

/// The number type that the activity models use for exact derivatives
using Dual8 = DualN<8>;

}  // namespace gems3k

#endif  // S_DUAL_H
