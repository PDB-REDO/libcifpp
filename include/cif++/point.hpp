/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2020 NKI/AVL, Netherlands Cancer Institute
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 *    list of conditions and the following disclaimer
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
 * ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#pragma once

#if defined(CIFPP_CXX_MODULE)
# if not defined(CIFPP_BUILDING_MODULE)
#  error "CIF++ classic headers cannot be included directly when CIFPP_CXX_MODULE is defined; use 'import cifpp;' instead"
# endif
#else
# include "cif++/export.hpp"

# include <algorithm>
# include <array>
# include <cassert>
# include <cmath>
# include <complex>
# include <cstddef>
# include <cstdint>
# include <cstdlib>
# include <format>
# include <functional>
# include <iterator>
# include <limits>
# include <numbers>
# include <numeric>
# include <optional>
# include <ostream>
# include <ranges>
# include <span>
# include <stack>
# include <tuple>
# include <type_traits>
# include <utility>
# include <valarray>
# include <vector>

# if __has_include(<clipper/core/coords.h>)
#  define HAVE_LIBCLIPPER 1
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wignored-qualifiers"
#  include <clipper/core/clipper_types.h>
#  include <clipper/core/coords.h>
#  pragma GCC diagnostic pop
# endif
#endif

/// @file point.hpp
///
/// This file contains the definition for *cif::point* as well as
/// lots of routines and classes that can manipulate points.
///

namespace cif
{

// --------------------------------------------------------------------
///
/// @brief A stripped down quaternion implementation, based on boost::math::quaternion
///
/// We use quaternions to do rotations in 3d space. Quaternions are faster than
/// matrix calculations and they also suffer less from drift caused by rounding
/// errors.
///
/// Like complex number, quaternions do have a meaningful notion of "real part",
/// but unlike them there is no meaningful notion of "imaginary part".
/// Instead there is an "unreal part" which itself is a quaternion, and usually
/// nothing simpler (as opposed to the complex number case).
/// However, for practicality, there are accessors for the other components
/// (these are necessary for the templated copy constructor, for instance).
///
/// @note Quaternion multiplication is *NOT* commutative;
/// symbolically, "q *= rhs;" means "q = q * rhs;"
/// and "q /= rhs;" means "q = q * inverse_of(rhs);"
///

CIFPP_EXPORT template <typename T>
class quaternion_type
{
  public:
	/// @brief the value type of the elements, usually this is float
	using value_type = T;

	/// @brief constructor with the four members
	constexpr explicit quaternion_type(value_type const &value_a = {}, value_type const &value_b = {}, value_type const &value_c = {}, value_type const &value_d = {})
		: a(value_a)
		, b(value_b)
		, c(value_c)
		, d(value_d)
	{
	}

	/// @brief constructor taking two complex values as input
	constexpr explicit quaternion_type(std::complex<value_type> const &z0, std::complex<value_type> const &z1 = std::complex<value_type>())
		: a(z0.real())
		, b(z0.imag())
		, c(z1.real())
		, d(z1.imag())
	{
	}

	constexpr quaternion_type(quaternion_type const &) = default; ///< Copy constructor
	constexpr quaternion_type(quaternion_type &&) = default;      ///< Copy constructor

	/// @brief Copy constructor accepting a quaternion with a different value_type
	template <typename X>
	constexpr explicit quaternion_type(quaternion_type<X> const &rhs)
		: a(static_cast<value_type>(rhs.a))
		, b(static_cast<value_type>(rhs.b))
		, c(static_cast<value_type>(rhs.c))
		, d(static_cast<value_type>(rhs.d))
	{
	}

	// accessors

	/// @brief See class description, return the *real* part of the quaternion
	[[nodiscard]] constexpr value_type real() const
	{
		return a;
	}

	/// @brief See class description, return the *unreal* part of the quaternion
	[[nodiscard]] constexpr quaternion_type unreal() const
	{
		return { 0, b, c, d };
	}

	/// @brief swap
	constexpr void swap(quaternion_type &o) noexcept
	{
		std::swap(a, o.a);
		std::swap(b, o.b);
		std::swap(c, o.c);
		std::swap(d, o.d);
	}

	// assignment operators

	/// @brief Assignment operator accepting a quaternion with optionally another value_type
	template <typename X>
	constexpr quaternion_type &operator=(quaternion_type<X> const &rhs)
	{
		a = static_cast<value_type>(rhs.a);
		b = static_cast<value_type>(rhs.b);
		c = static_cast<value_type>(rhs.c);
		d = static_cast<value_type>(rhs.d);

		return *this;
	}

	/// @brief Assignment operator
	constexpr quaternion_type &operator=(quaternion_type const &rhs) = default;

	/// @brief Assignment operator that sets the *real* part to @a rhs and the *unreal* parts to zero
	constexpr quaternion_type &operator=(value_type const &rhs)
	{
		a = rhs;

		b = c = d = static_cast<value_type>(0);

		return *this;
	}

	/// @brief Assignment operator that sets the *real* part to the real part of @a rhs
	/// and the first *unreal* part to the imaginary part of of @a rhs. The other *unreal*
	// parts are set to zero.
	constexpr quaternion_type &operator=(std::complex<value_type> const &rhs)
	{
		a = rhs.real();
		b = rhs.imag();

		c = d = static_cast<value_type>(0);

		return *this;
	}

	// other assignment-related operators

	/// @brief operator += adding value @a rhs to the *real* part
	constexpr quaternion_type &operator+=(value_type const &rhs)
	{
		a += rhs;
		return *this;
	}

	/// @brief operator += adding the real part of @a rhs to the *real* part
	/// and the imaginary part of @a rhs to the first *unreal* part
	constexpr quaternion_type &operator+=(std::complex<value_type> const &rhs)
	{
		a += std::real(rhs);
		b += std::imag(rhs);
		return *this;
	}

	/// @brief operator += adding the parts of @a rhs to the equivalent part of this
	template <class X>
	constexpr quaternion_type &operator+=(quaternion_type<X> const &rhs)
	{
		a += rhs.a;
		b += rhs.b;
		c += rhs.c;
		d += rhs.d;
		return *this;
	}

	/// @brief operator -= subtracting value @a rhs from the *real* part
	constexpr quaternion_type &operator-=(value_type const &rhs)
	{
		a -= rhs;
		return *this;
	}

	/// @brief operator -= subtracting the real part of @a rhs from the *real* part
	/// and the imaginary part of @a rhs from the first *unreal* part
	constexpr quaternion_type &operator-=(std::complex<value_type> const &rhs)
	{
		a -= std::real(rhs);
		b -= std::imag(rhs);
		return *this;
	}

	/// @brief operator -= subtracting the parts of @a rhs from the equivalent part of this
	template <class X>
	constexpr quaternion_type &operator-=(quaternion_type<X> const &rhs)
	{
		a -= rhs.a;
		b -= rhs.b;
		c -= rhs.c;
		d -= rhs.d;
		return *this;
	}

	/// @brief multiply all parts with value @a rhs
	constexpr quaternion_type &operator*=(value_type const &rhs)
	{
		a *= rhs;
		b *= rhs;
		c *= rhs;
		d *= rhs;
		return *this;
	}

	/// @brief multiply with complex number @a rhs
	constexpr quaternion_type &operator*=(std::complex<value_type> const &rhs)
	{
		value_type ar = rhs.real();
		value_type br = rhs.imag();
		quaternion_type result(a * ar - b * br, a * br + b * ar, c * ar + d * br, -c * br + d * ar);
		swap(result);
		return *this;
	}

	/// @brief multiply @a a with @a b and return the result
	friend constexpr quaternion_type operator*(const quaternion_type &a, const quaternion_type &b)
	{
		auto result = a;
		result *= b;
		return result;
	}

	/// @brief multiply with quaternion @a rhs
	template <typename X>
	constexpr quaternion_type &operator*=(quaternion_type<X> const &rhs)
	{
		auto ar = static_cast<value_type>(rhs.a);
		auto br = static_cast<value_type>(rhs.b);
		auto cr = static_cast<value_type>(rhs.c);
		auto dr = static_cast<value_type>(rhs.d);

		quaternion_type result(a * ar - b * br - c * cr - d * dr, a * br + b * ar + c * dr - d * cr, a * cr - b * dr + c * ar + d * br, a * dr + b * cr - c * br + d * ar);
		swap(result);
		return *this;
	}

	/// @brief divide all parts by @a rhs
	constexpr quaternion_type &operator/=(value_type const &rhs)
	{
		a /= rhs;
		b /= rhs;
		c /= rhs;
		d /= rhs;
		return *this;
	}

	/// @brief divide by complex number @a rhs
	constexpr quaternion_type &operator/=(std::complex<value_type> const &rhs)
	{
		value_type ar = rhs.real();
		value_type br = rhs.imag();
		value_type denominator = ar * ar + br * br;
		quaternion_type result((+a * ar + b * br) / denominator, (-a * br + b * ar) / denominator, (+c * ar - d * br) / denominator, (+c * br + d * ar) / denominator);
		swap(result);
		return *this;
	}

	/// @brief divide by quaternion @a rhs
	template <typename X>
	constexpr quaternion_type &operator/=(quaternion_type<X> const &rhs)
	{
		auto ar = static_cast<value_type>(rhs.a);
		auto br = static_cast<value_type>(rhs.b);
		auto cr = static_cast<value_type>(rhs.c);
		auto dr = static_cast<value_type>(rhs.d);

		value_type denominator = ar * ar + br * br + cr * cr + dr * dr;
		quaternion_type result((+a * ar + b * br + c * cr + d * dr) / denominator, (-a * br + b * ar - c * dr + d * cr) / denominator, (-a * cr + b * dr + c * ar - d * br) / denominator, (-a * dr - b * cr + c * br + d * ar) / denominator);
		swap(result);
		return *this;
	}

	/// @brief normalise the values so that the length of the result is exactly 1
	friend constexpr quaternion_type normalize(quaternion_type q)
	{
		std::valarray<value_type> t(4);

		t[0] = q.a;
		t[1] = q.b;
		t[2] = q.c;
		t[3] = q.d;

		t *= t;

		value_type length = std::sqrt(t.sum());

		if (length > 0.001)
			q /= static_cast<value_type>(length);
		else
			q = quaternion_type(1, 0, 0, 0);

		return q;
	}

	/// @brief return the conjugate of this
	friend constexpr quaternion_type conj(quaternion_type q)
	{
		return quaternion_type{ +q.a, -q.b, -q.c, -q.d };
	}

	[[nodiscard]] constexpr value_type get_a() const { return a; } ///< Return part a
	[[nodiscard]] constexpr value_type get_b() const { return b; } ///< Return part b
	[[nodiscard]] constexpr value_type get_c() const { return c; } ///< Return part c
	[[nodiscard]] constexpr value_type get_d() const { return d; } ///< Return part d

	/// @brief compare with @a rhs
	constexpr bool operator==(const quaternion_type &rhs) const
	{
		return a == rhs.a and b == rhs.b and c == rhs.c and d == rhs.d;
	}

	/// @brief compare with @a rhs
	constexpr bool operator!=(const quaternion_type &rhs) const
	{
		return a != rhs.a or b != rhs.b or c != rhs.c or d != rhs.d;
	}

	/// @brief test for all zero values
	constexpr explicit operator bool() const
	{
		return a != 0 or b != 0 or c != 0 or d != 0;
	}

	/// @brief for debugging e.g.
	friend std::ostream &operator<<(std::ostream &os, const quaternion_type &rhs)
	{
		os << std::format("{{ a: {}, b: {}, c: {}, d: {} }}", rhs.a, rhs.b, rhs.c, rhs.d);
		return os;
	}

  private:
	value_type a, b, c, d;
};

///
/// @brief This code is similar to the code in boost so I copy the documentation as well:
///
/// > spherical is a simple transposition of polar, it takes as inputs a (positive)
/// > magnitude and a point on the hypersphere, given by three angles. The first of
/// > these, theta has a natural range of -pi to +pi, and the other two have natural
/// > ranges of -pi/2 to +pi/2 (as is the case with the usual spherical coordinates in
/// > **R**<sup>3</sup>). Due to the many symmetries and periodicities, nothing untoward happens if
/// > the magnitude is negative or the angles are outside their natural ranges. The
/// > expected degeneracies (a magnitude of zero ignores the angles settings...) do
/// > happen however.
///

CIFPP_EXPORT template <typename T>
inline quaternion_type<T> spherical(T const &rho, T const &theta, T const &phi1, T const &phi2)
{
	T cos_phi1 = std::cos(phi1);
	T cos_phi2 = std::cos(phi2);

	T a = std::cos(theta) * cos_phi1 * cos_phi2;
	T b = std::sin(theta) * cos_phi1 * cos_phi2;
	T c = std::sin(phi1) * cos_phi2;
	T d = std::sin(phi2);

	quaternion_type result(a, b, c, d);
	result *= rho;

	return result;
}

/// @brief By default we use the float version of a quaternion
CIFPP_EXPORT using quaternion = quaternion_type<float>;

// --------------------------------------------------------------------

///
/// @brief 3D point: a location with x, y and z coordinates as floating point.
///
/// Note that you can simply use structured binding to get access to the
/// individual parts like so:
///
/// @code{.cpp}
/// float x, y, z;
/// tie(x, y, z) = atom.get_location();
/// @endcode
///

CIFPP_EXPORT template <typename F>
struct point_type
{
	/// @brief the value type of the x, y and z members
	using value_type = F;

	value_type m_x, ///< The x part of the location
		m_y,        ///< The y part of the location
		m_z;        ///< The z part of the location

	/// @brief default constructor, initialises the values to zero
	constexpr point_type()
		: m_x(0)
		, m_y(0)
		, m_z(0)
	{
	}

	/// @brief constructor taking three values
	constexpr point_type(value_type x, value_type y, value_type z)
		: m_x(x)
		, m_y(y)
		, m_z(z)
	{
	}

	/// @brief Copy constructor
	template <typename PF>
	constexpr point_type(const point_type<PF> &pt)
		: m_x(static_cast<F>(pt.m_x))
		, m_y(static_cast<F>(pt.m_y))
		, m_z(static_cast<F>(pt.m_z))
	{
	}

	/// @brief constructor taking a tuple of three values
	constexpr point_type(const std::tuple<value_type, value_type, value_type> &pt)
		: point_type(std::get<0>(pt), std::get<1>(pt), std::get<2>(pt))
	{
	}

#if HAVE_LIBCLIPPER
	/// @brief Construct a point using the values in clipper coordinate @a pt
	constexpr point_type(const clipper::Coord_orth &pt)
		: m_x(pt[0])
		, m_y(pt[1])
		, m_z(pt[2])
	{
	}

	/// @brief Assign a point using the values in clipper coordinate @a rhs
	constexpr point_type &operator=(const clipper::Coord_orth &rhs)
	{
		m_x = rhs[0];
		m_y = rhs[1];
		m_z = rhs[2];
		return *this;
	}
#endif

	/// @brief Assignment operator
	template <typename PF>
	constexpr point_type &operator=(const point_type<PF> &rhs)
	{
		m_x = static_cast<F>(rhs.m_x);
		m_y = static_cast<F>(rhs.m_y);
		m_z = static_cast<F>(rhs.m_z);
		return *this;
	}

	[[nodiscard]] constexpr value_type &get_x() { return m_x; }      ///< Get a reference to x
	[[nodiscard]] constexpr value_type get_x() const { return m_x; } ///< Get the value of x
	constexpr void set_x(value_type x) { m_x = x; }                  ///< Set the value of x to @a x

	[[nodiscard]] constexpr value_type &get_y() { return m_y; }      ///< Get a reference to y
	[[nodiscard]] constexpr value_type get_y() const { return m_y; } ///< Get the value of y
	constexpr void set_y(value_type y) { m_y = y; }                  ///< Set the value of y to @a y

	[[nodiscard]] constexpr value_type &get_z() { return m_z; }      ///< Get a reference to z
	[[nodiscard]] constexpr value_type get_z() const { return m_z; } ///< Get the value of z
	constexpr void set_z(value_type z) { m_z = z; }                  ///< Set the value of z to @a z

	/// @brief add @a rhs
	constexpr point_type &operator+=(const point_type &rhs)
	{
		m_x += rhs.m_x;
		m_y += rhs.m_y;
		m_z += rhs.m_z;

		return *this;
	}

	/// @brief add @a d to all members
	constexpr point_type &operator+=(value_type d)
	{
		m_x += d;
		m_y += d;
		m_z += d;

		return *this;
	}

	/// @brief Add the points @a lhs and @a rhs and return the result
	template <typename F2>
	friend constexpr auto operator+(const point_type &lhs, const point_type<F2> &rhs)
	{
		return point_type<std::common_type_t<value_type, F2>>(lhs.m_x + rhs.m_x, lhs.m_y + rhs.m_y, lhs.m_z + rhs.m_z);
	}

	/// @brief subtract @a rhs
	constexpr point_type &operator-=(const point_type &rhs)
	{
		m_x -= rhs.m_x;
		m_y -= rhs.m_y;
		m_z -= rhs.m_z;

		return *this;
	}

	/// @brief subtract @a d from all members
	constexpr point_type &operator-=(value_type d)
	{
		m_x -= d;
		m_y -= d;
		m_z -= d;

		return *this;
	}

	/// @brief Subtract the points @a lhs and @a rhs and return the result
	template <typename F2>
	friend constexpr auto operator-(const point_type &lhs, const point_type<F2> &rhs)
	{
		return point_type<std::common_type_t<value_type, F2>>(lhs.m_x - rhs.m_x, lhs.m_y - rhs.m_y, lhs.m_z - rhs.m_z);
	}

	/// @brief Return the negative copy of @a pt
	friend constexpr point_type operator-(const point_type &pt)
	{
		return point_type(-pt.m_x, -pt.m_y, -pt.m_z);
	}

	/// @brief multiply all members with @a rhs
	constexpr point_type &operator*=(value_type rhs)
	{
		m_x *= rhs;
		m_y *= rhs;
		m_z *= rhs;
		return *this;
	}

	/// @brief multiply point @a pt with value @a f and return the result
	template <typename F2>
	friend constexpr auto operator*(const point_type &pt, F2 f)
	{
		return point_type<std::common_type_t<value_type, F2>>(pt.m_x * f, pt.m_y * f, pt.m_z * f);
	}

	/// @brief multiply point @a pt with value @a f and return the result
	template <typename F2>
	friend constexpr auto operator*(F2 f, const point_type &pt)
	{
		return point_type<std::common_type_t<value_type, F2>>(pt.m_x * f, pt.m_y * f, pt.m_z * f);
	}

	/// @brief divide all members by @a rhs
	constexpr point_type &operator/=(value_type rhs)
	{
		m_x /= rhs;
		m_y /= rhs;
		m_z /= rhs;
		return *this;
	}

	/// @brief divide point @a pt by value @a f and return the result
	template <typename F2>
	friend constexpr auto operator/(const point_type &pt, F2 f)
	{
		return point_type<std::common_type_t<value_type, F2>>(pt.m_x / f, pt.m_y / f, pt.m_z / f);
	}

	///
	/// @brief looking at this point as a vector, normalise it which
	/// means dividing all members by the length making the length
	/// effectively 1.
	///
	/// @return The previous length of this vector
	///
	constexpr value_type normalize()
	{
		auto length = m_x * m_x + m_y * m_y + m_z * m_z;
		if (length > 0)
		{
			length = std::sqrt(length);
			operator/=(length);
		}
		return length;
	}

	/// @brief Rotate this point using the quaterion @a q
	constexpr void rotate(const quaternion &q)
	{
		quaternion_type<value_type> p(0, m_x, m_y, m_z);

		p = q * p * conj(q);

		m_x = p.get_b();
		m_y = p.get_c();
		m_z = p.get_d();
	}

	/// @brief Rotate this point using the quaterion @a q by first
	/// moving the point to @a pivot and after rotating moving it
	/// back
	constexpr void rotate(const quaternion &q, point_type pivot)
	{
		operator-=(pivot);
		rotate(q);
		operator+=(pivot);
	}

#if HAVE_LIBCLIPPER
	/// @brief Make it possible to pass a point to clipper functions expecting a clipper coordinate
	operator clipper::Coord_orth() const
	{
		return clipper::Coord_orth(m_x, m_y, m_z);
	}
#endif

	/// @brief Allow access to this point as if it is a tuple of three const value_type's
	constexpr operator std::tuple<const value_type &, const value_type &, const value_type &>() const
	{
		return std::make_tuple(std::ref(m_x), std::ref(m_y), std::ref(m_z));
	}

	/// @brief Allow access to this point as if it is a tuple of three value_type's
	constexpr operator std::tuple<value_type &, value_type &, value_type &>()
	{
		return std::make_tuple(std::ref(m_x), std::ref(m_y), std::ref(m_z));
	}

#if defined(__cpp_impl_three_way_comparison)
	/// @brief a default spaceship operator
	constexpr auto operator<=>(const point_type &rhs) const = default;
#else
	/// @brief a default equals operator
	constexpr bool operator==(const point_type &rhs) const
	{
		return m_x == rhs.m_x and m_y == rhs.m_y and m_z == rhs.m_z;
	}

	/// @brief a default not-equals operator
	constexpr bool operator!=(const point_type &rhs) const
	{
		return not operator==(rhs);
	}
#endif

	// consider point as a vector... perhaps I should rename point?

	/// @brief looking at the point as if it is a vector, return the squared length
	[[nodiscard]] constexpr value_type length_sq() const
	{
		return m_x * m_x + m_y * m_y + m_z * m_z;
	}

	/// @brief looking at the point as if it is a vector, return the length
	[[nodiscard]] constexpr value_type length() const
	{
		return std::sqrt(length_sq());
	}

	/// @brief Print out the point @a pt to @a os
	friend std::ostream &operator<<(std::ostream &os, const point_type &pt)
	{
		os << '(' << pt.m_x << ',' << pt.m_y << ',' << pt.m_z << ')';
		return os;
	}
};

/// @brief By default we use points with float value_type
CIFPP_EXPORT using point = point_type<float>;

// --------------------------------------------------------------------
// several standard 3d operations

/// @brief return the squared distance between points @a a and @a b
CIFPP_EXPORT template <typename F1, typename F2>
constexpr auto distance_squared(const point_type<F1> &a, const point_type<F2> &b)
{
	return (a.m_x - b.m_x) * (a.m_x - b.m_x) +
	       (a.m_y - b.m_y) * (a.m_y - b.m_y) +
	       (a.m_z - b.m_z) * (a.m_z - b.m_z);
}

/// @brief return the distance between points @a a and @a b
CIFPP_EXPORT template <typename F1, typename F2>
constexpr auto distance(const point_type<F1> &a, const point_type<F2> &b)
{
	return std::sqrt(
		(a.m_x - b.m_x) * (a.m_x - b.m_x) +
		(a.m_y - b.m_y) * (a.m_y - b.m_y) +
		(a.m_z - b.m_z) * (a.m_z - b.m_z));
}

/// @brief return the dot product between the vectors @a a and @a b
CIFPP_EXPORT template <typename F1, typename F2>
inline constexpr auto dot_product(const point_type<F1> &a, const point_type<F2> &b)
{
	return a.m_x * b.m_x + a.m_y * b.m_y + a.m_z * b.m_z;
}

/// @brief return the cross product between the vectors @a a and @a b
CIFPP_EXPORT template <typename F1, typename F2>
inline constexpr auto cross_product(const point_type<F1> &a, const point_type<F2> &b)
{
	return point_type<std::common_type_t<F1, F2>>(
		a.m_y * b.m_z - b.m_y * a.m_z,
		a.m_z * b.m_x - b.m_z * a.m_x,
		a.m_x * b.m_y - b.m_x * a.m_y);
}

/// @brief return the squared norm of point @a p
CIFPP_EXPORT template <typename F>
constexpr F norm_squared(const point_type<F> &p)
{
	return p.m_x * p.m_x + p.m_y * p.m_y + p.m_z * p.m_z;
}

/// @brief return the norm of point @a p
CIFPP_EXPORT template <typename F>
constexpr point_type<F> norm(const point_type<F> &p)
{
	return std::sqrt(norm_squared(p));
}

/// @brief return the point where two lines intersect, or an empty value if they don't intersect at all
CIFPP_EXPORT template <typename F>
std::optional<cif::point> line_line_intersection(const point_type<F> &p1,
	const point_type<F> &p2, const point_type<F> &p3, const point_type<F> &p4)
{
	auto p13 = p1 - p3;
	auto p43 = p4 - p3;
	if (std::abs(p43.m_x) < std::numeric_limits<F>::epsilon() and std::abs(p43.m_y) < std::numeric_limits<F>::epsilon() and std::abs(p43.m_z) < std::numeric_limits<F>::epsilon())
		return std::nullopt;

	auto p21 = p2 - p1;
	if (std::abs(p21.m_x) < std::numeric_limits<F>::epsilon() and std::abs(p21.m_y) < std::numeric_limits<F>::epsilon() and std::abs(p21.m_z) < std::numeric_limits<F>::epsilon())
		return std::nullopt;

	auto d1343 = cif::dot_product(p43, p13);
	auto d4321 = cif::dot_product(p43, p21);
	auto d1321 = cif::dot_product(p13, p21);
	auto d4343 = cif::dot_product(p43, p43);
	auto d2121 = cif::dot_product(p21, p21);

	auto denom = d2121 * d4343 - d4321 * d4321;
	if (std::abs(denom) < std::numeric_limits<F>::epsilon())
		return std::nullopt;

	auto numer = d1343 * d4321 - d1321 * d4343;

	auto mua = numer / denom;
	auto mub = (d1343 + d4321 * mua) / d4343;

	auto pa = p1 + mua * p21;
	auto pb = p3 + mub * p43;

	return { (pa + pb) / 2 };
}

/// @brief return the angle in degrees between the vectors from point @a p2 to @a p1 and @a p2 to @a p3
CIFPP_EXPORT template <typename F>
constexpr auto angle(const point_type<F> &p1, const point_type<F> &p2, const point_type<F> &p3)
{
	point_type<F> v1 = p1 - p2;
	point_type<F> v2 = p3 - p2;

	return std::acos(dot_product(v1, v2) / (v1.length() * v2.length())) * 180 / std::numbers::pi_v<F>;
}

/// @brief return the dihedral angle in degrees for the four points @a p1, @a p2, @a p3 and @a p4
///
/// See https://en.wikipedia.org/wiki/Dihedral_angle for an explanation of what a dihedral angle is
CIFPP_EXPORT template <typename F>
constexpr auto dihedral_angle(const point_type<F> &p1, const point_type<F> &p2, const point_type<F> &p3, const point_type<F> &p4)
{
	point_type<F> v12 = p1 - p2; // vector from p2 to p1
	point_type<F> v43 = p4 - p3; // vector from p3 to p4

	point_type<F> z = p2 - p3; // vector from p3 to p2

	point_type<F> p = cross_product(z, v12);
	point_type<F> x = cross_product(z, v43);
	point_type<F> y = cross_product(z, x);

	auto u = dot_product(x, x);
	auto v = dot_product(y, y);

	F result = 360;
	if (u > 0 and v > 0)
	{
		u = dot_product(p, x) / std::sqrt(u);
		v = dot_product(p, y) / std::sqrt(v);
		if (u != 0 or v != 0)
			result = std::atan2(v, u) * static_cast<F>(180 / std::numbers::pi_v<F>);
	}

	return result;
}

/// @brief return the cosinus angle for the four points @a p1, @a p2, @a p3 and @a p4
CIFPP_EXPORT template <typename F>
constexpr auto cosinus_angle(const point_type<F> &p1, const point_type<F> &p2, const point_type<F> &p3, const point_type<F> &p4)
{
	point_type<F> v12 = p1 - p2;
	point_type<F> v34 = p3 - p4;

	auto x = dot_product(v12, v12) * dot_product(v34, v34);

	return x > 0 ? dot_product(v12, v34) / std::sqrt(x) : 0;
}

/// @brief return the distance from point @a p to the line from @a l1 to @a l2
CIFPP_EXPORT template <typename F>
constexpr auto distance_point_to_line(const point_type<F> &l1, const point_type<F> &l2, const point_type<F> &p)
{
	auto line = l2 - l1;
	auto p_to_l1 = p - l1;
	auto p_to_l2 = p - l2;
	auto cross = cross_product(p_to_l1, p_to_l2);
	return cross.length() / line.length();
}

/// @brief return the smallest sphere around the points in @a pts
///
/// If @a pts is empty, a zero-radius sphere at the origin is returned.
CIFPP_EXPORT std::tuple<point, float> smallest_sphere_around_points(std::vector<point> pts);

// --------------------------------------------------------------------
///
/// @brief For e.g. simulated annealing, returns a new point that is moved in
/// a random direction with a distance randomly chosen from a normal
/// distribution with a stddev of offset.
///
CIFPP_EXPORT point nudge(point p, float offset);

// --------------------------------------------------------------------

/// @brief Return a quaternion created from angle @a angle and axis @a axis
CIFPP_EXPORT quaternion construct_from_angle_axis(float angle, point axis);

/// @brief Return a tuple of an angle and an axis for quaternion @a q
CIFPP_EXPORT std::tuple<float, point> quaternion_to_angle_axis(quaternion q);

/// @brief Given four points and an angle, return the quaternion required to rotate
/// point p4 along the p2-p3 axis and around point p3 to obtain the required within
/// an accuracy of esd
CIFPP_EXPORT quaternion construct_for_dihedral_angle(point p1, point p2, point p3, point p4,
	float angle, float esd);

/// @brief Return the point that is the centroid of all the points in @a pts
/// @throws std::invalid_argument if @a pts is empty
CIFPP_EXPORT point centroid(const std::vector<point> &pts);

/// @brief Move all the points in @a pts so that their centroid is at the origin
/// (0, 0, 0) and return the offset used (the former centroid)
/// @throws std::invalid_argument if @a pts is empty
CIFPP_EXPORT point center_points(std::vector<point> &pts);

/// @brief Returns how the two sets of points @a a and \b b can be aligned
///
/// @param a	The first set of points
/// @param b    The second set of points
/// @result     The quaternion which should be applied to the points in @a a to
///             obtain the best superposition.
/// @throws std::invalid_argument if @a a and @a b are empty or have different sizes
CIFPP_EXPORT quaternion align_points(const std::vector<point> &a, const std::vector<point> &b);

/// @brief The RMSd for the points in @a a and @a b
/// @throws std::invalid_argument if @a a and @a b are empty or have different sizes
CIFPP_EXPORT double RMSd(const std::vector<point> &a, const std::vector<point> &b);

// --------------------------------------------------------------------

/// @brief Constrains a projection callable for use with spatial_index.
///
/// A projection must be invocable with a `const T &` and produce a value
/// assignable to `cif::point`.
///
/// @tparam Projection The callable type to test.
/// @tparam T The indexed element type passed to the projection.
CIFPP_EXPORT template <typename Projection, typename T>
concept SpatialProjection = requires(const Projection &proj, cif::point &pt, const T &t)
{
	pt = std::invoke(proj, t);
};

/// @brief A 3D k-d tree spatial index for radius queries.
///
/// Builds a balanced k-d tree over the elements of a vector, splitting on
/// alternating x, y and z axes. Queries return pointers to all elements whose
/// projected location lies within a given distance of a query point.
///
/// @tparam T The type of the indexed elements. Must be the element type of
///         the vector supplied to the constructor.
/// @tparam Projection A callable satisfying @ref SpatialProjection<T>
///         that maps a `const T &` to a `cif::point`. It is invoked for every
///         element during construction and for candidate elements during a
///         query.
///
/// @warning This class is a non-owning view over the indexed data. The vector
///          passed to the constructor must outlive the `spatial_index`, and it
///          must not be modified or reallocated while the index is in use.
///          Pointers returned by nearby() are borrowed from that vector and
///          become invalid if it is destroyed or modified.
CIFPP_EXPORT template <typename T, SpatialProjection<T> Projection>
class spatial_index
{
  public:
	/// @brief Constructs a spatial index over @p data.
	///
	/// The tree is built in O(n log n) average time using median partitioning
	/// with `std::ranges::nth_element`. An empty input produces an empty
	/// index that is safe to query and destroy.
	///
	/// @param data The elements to index. The vector is stored by reference
	///        and must outlive this index and remain unmodified while the
	///        index is in use.
	/// @param proj Callable mapping each element to its 3D `cif::point`.
	///        It is stored and reused for distance checks during queries.
	///
	/// @pre @p proj satisfies @ref SpatialProjection<T> for `Projection`.
	/// @throw May propagate any exception thrown by @p proj or by container
	///        allocation during tree construction.
	spatial_index(const std::vector<T> &data, Projection proj)
		: m_data(&data)
		, m_proj(std::move(proj))
	{
		std::vector<size_t> index(m_data->size());
		std::iota(index.begin(), index.end(), 0);

		std::vector<cif::point> pts;
		pts.reserve(m_data->size());
		std::ranges::transform(data, std::back_inserter(pts), m_proj);

		m_cache.reserve(2 * index.size() + 1);
		m_cache.emplace_back(node{});
		m_root = create_node(index, pts, 0);
	}

	/// @brief Copy constructor
	spatial_index(const spatial_index &rhs)
		: m_data(rhs.m_data)
		, m_proj(rhs.m_proj)
		, m_cache(rhs.m_cache)
		, m_root(rhs.m_root)
	{
	}

	/// @brief Move constructor
	spatial_index(spatial_index &&rhs) noexcept
	{
		swap(*this, rhs);
	}

	/// @brief Move assignment.
	spatial_index &operator=(spatial_index &&rhs) noexcept
	{
		swap(*this, rhs);
		return *this;
	}

	/// @brief Swap indices
	friend void swap(spatial_index &a, spatial_index &b) noexcept
	{
		std::swap(a.m_data, b.m_data);
		std::swap(a.m_proj, b.m_proj);
		std::swap(a.m_cache, b.m_cache);
		std::swap(a.m_root, b.m_root);
	}

	/// @brief Finds all indexed elements within @p distance of @p pt.
	///
	/// Traverses the k-d tree, pruning subtrees whose splitting plane lies
	/// entirely outside the query sphere's bounding box. Elements are included
	/// when their Euclidean distance to @p pt is less than or equal to
	/// @p distance.
	///
	/// @param pt The query point.
	/// @param distance The maximum distance, in the same units as the
	///        projected coordinates. Negative values match no elements.
	/// @return Pointers to all matching elements. The result order is
	///         unspecified (it follows the tree traversal order, not distance
	///         order). Every indexed element is visited at most once; distinct
	///         elements mapped to the same point are all returned when within
	///         range. The element mapped to @p pt itself is included if
	///         `distance >= 0`.
	///
	/// @note Returned pointers refer to elements of the vector passed to the
	///       constructor and are valid only while that vector remains alive
	///       and unmodified.
	/// @note This member function does not modify the index.
	std::vector<T const *> nearby(cif::point pt, float distance) const
	{
		std::vector<T const *> result;

		if (m_root == 0)
			return result;

		std::stack<std::tuple<size_t, int>> s;

		s.emplace(m_root, 0);

		while (not s.empty())
		{
			auto [n_ix, lvl] = s.top();
			s.pop();

			auto &n = m_cache[n_ix];

			if (n.m_left == 0 and n.m_right == 0)
			{
				assert(n.m_ix < m_data->size());
				auto &a = (*m_data)[n.m_ix];

				if (cif::distance(pt, std::invoke(m_proj, a)) <= distance)
					result.emplace_back(&a);
			}
			else
			{
				switch (lvl % 3)
				{
					case 0:
						if (n.m_left and pt.get_x() <= n.m_v + distance)
							s.emplace(n.m_left, lvl + 1);
						if (n.m_right and pt.get_x() >= n.m_v - distance)
							s.emplace(n.m_right, lvl + 1);
						break;

					case 1:
						if (n.m_left and pt.get_y() <= n.m_v + distance)
							s.emplace(n.m_left, lvl + 1);
						if (n.m_right and pt.get_y() >= n.m_v - distance)
							s.emplace(n.m_right, lvl + 1);
						break;

					case 2:
						if (n.m_left and pt.get_z() <= n.m_v + distance)
							s.emplace(n.m_left, lvl + 1);
						if (n.m_right and pt.get_z() >= n.m_v - distance)
							s.emplace(n.m_right, lvl + 1);
						break;

					default: std::unreachable();
				}
			}
		}

		return result;
	}

  private:
	struct node
	{
		float m_v;
		size_t m_ix;
		size_t m_left = 0, m_right = 0;
	};

	size_t create_node(std::span<size_t> index, const std::vector<cif::point> &pts, int level)
	{
		if (index.empty())
			return 0;

		auto median = index.size() / 2;

		std::ranges::nth_element(index, index.begin() + median, {}, [&pts, level](size_t ix)
			{
				switch (level % 3)
				{
					case 0: return pts[ix].get_x();
					case 1: return pts[ix].get_y();
					case 2: return pts[ix].get_z();
					default: std::unreachable();
				} });

		float v;
		switch (level % 3)
		{
			case 0: v = pts[index[median]].get_x(); break;
			case 1: v = pts[index[median]].get_y(); break;
			case 2: v = pts[index[median]].get_z(); break;
			default: std::unreachable();
		}

		auto result = m_cache.size();
		m_cache.emplace_back(v);

		if (index.size() == 1)
			m_cache[result].m_ix = index[median];
		else
		{
			m_cache[result].m_left = create_node(index.subspan(0, median), pts, level + 1);
			m_cache[result].m_right = create_node(index.subspan(median), pts, level + 1);
		}

		return result;
	}

	const std::vector<T> *m_data;
	Projection m_proj{};
	std::vector<node> m_cache;
	size_t m_root = 0;
};

} // namespace cif
