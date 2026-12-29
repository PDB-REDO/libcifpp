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

# include <charconv>
# include <cstddef>
# include <cstdint>
# include <iterator>
# include <set>
# include <sstream>
# include <string>
# include <string_view>
# include <tuple>
# include <type_traits>
# include <utility>
# include <vector>
#endif

/// @file text.hpp
///
/// Various text manipulating routines
///

namespace cif
{

// --------------------------------------------------------------------

// some basic utilities: Since we're using ASCII input only, we define for optimisation
// our own case conversion routines.

/// @brief return whether string @a is equal to string @a b ignoring changes in character case
CIFPP_EXPORT bool iequals(std::string_view a, std::string_view b) noexcept;

/// @brief compare string @a is to string @a b ignoring changes in character case
CIFPP_EXPORT int icompare(std::string_view a, std::string_view b) noexcept;

/// @brief return whether string @a is equal to string @a b ignoring changes in character case
CIFPP_EXPORT bool iequals(const char *a, const char *b) noexcept;

/// @brief compare string @a is to string @a b ignoring changes in character case
CIFPP_EXPORT int icompare(const char *a, const char *b) noexcept;

/// @brief convert the string @a s to lower case in situ
CIFPP_EXPORT void to_lower(std::string &s);

/// @brief return a lower case copy of string @a s
CIFPP_EXPORT std::string to_lower_copy(std::string_view s);

/// @brief convert the string @a s to upper case in situ
CIFPP_EXPORT void to_upper(std::string &s);

///
/// @brief Join the strings in the range [ @a a, @a e ) using
/// @a sep as separator
///
/// Example usage:
///
/// @code{.cpp}
/// std::vector<std::string> v{ "aap", "noot", "mies" };
///
/// assert(cif::join(v.begin(), v.end(), ", ") == "aap, noot, mies");
/// @endcode
///
///
CIFPP_EXPORT template <typename IterType>
std::string join(IterType b, IterType e, std::string_view sep)
{
	std::ostringstream s;

	if (b != e)
	{
		auto ai = b;
		auto ni = std::next(ai);

		for (;;)
		{
			s << *ai;

			if (ni == e)
				break;

			ai = ni;
			ni = std::next(ai);

			s << sep;
		}
	}

	return s.str();
}

///
/// @brief Join the strings in the array @a arr using @a sep as separator
///
/// Example usage:
///
/// @code{.cpp}
/// std::list<std::string> v{ "aap", "noot", "mies" };
///
/// assert(cif::join(v, ", ") == "aap, noot, mies");
/// @endcode
///
///
CIFPP_EXPORT template <typename V>
std::string join(const V &arr, std::string_view sep)
{
	return join(arr.begin(), arr.end(), sep);
}

///
/// @brief Split the string in @a s based on the characters in @a separators
///
/// Each of the characters in @a separators induces a split.
///
/// When suppress_empty is true, empty strings are not produced in the
/// resulting array.
///
/// Example:
///
/// @code{.cpp}
/// auto v = cif::split("aap:noot,,mies", ":,", true);
///
/// assert(v == std::vector{"aap", "noot", "mies"});
/// @endcode
///
///
CIFPP_EXPORT template <typename StringType = std::string_view>
std::vector<StringType> split(std::string_view s, std::string_view separators, bool suppress_empty = false)
{
	std::vector<StringType> result;

	auto b = s.data();
	auto e = b;

	while (e != s.data() + s.length())
	{
		if (separators.find(*e) != std::string_view::npos)
		{
			if (e > b or not suppress_empty)
				result.emplace_back(b, e - b);
			b = e = e + 1;
			continue;
		}

		++e;
	}

	if (e > b or not suppress_empty)
		result.emplace_back(b, e - b);

	return result;
}

///
/// @brief Replace all occurrences of @a what in string @a s with the string @a with
///
/// The string @a with may be empty in which case each occurrence of @a what is simply
/// deleted.
///
CIFPP_EXPORT void replace_all(std::string &s, std::string_view what, std::string_view with = {});

#if defined(__cpp_lib_starts_ends_with)

/// @brief return whether string @a s starts with @a with
CIFPP_EXPORT inline bool starts_with(const std::string &s, std::string_view with)
{
	return s.starts_with(with);
}

/// @brief return whether string @a s ends with @a with
CIFPP_EXPORT inline bool ends_with(std::string_view s, std::string_view with)
{
	return s.ends_with(with);
}

#else

/// @brief return whether string @a s starts with @a with
CIFPP_EXPORT inline bool starts_with(std::string s, std::string_view with)
{
	return s.compare(0, with.length(), with) == 0;
}

/// @brief return whether string @a s ends with @a with
CIFPP_EXPORT inline bool ends_with(std::string_view s, std::string_view with)
{
	return s.length() >= with.length() and s.compare(s.length() - with.length(), with.length(), with) == 0;
}

#endif

#if defined(__cpp_lib_string_contains)

/// @brief return whether string @a s contains @a q
CIFPP_EXPORT inline bool contains(std::string_view s, std::string_view q)
{
	return s.contains(q);
}

#else

/// @brief return whether string @a s contains @a q
CIFPP_EXPORT inline bool contains(std::string_view s, std::string_view q)
{
	return s.find(q) != std::string_view::npos;
}

#endif

/// @brief return whether string @a s contains @a q ignoring character case
CIFPP_EXPORT bool icontains(std::string_view s, std::string_view q);

/// @brief trim white space at the start of string @a s in situ
CIFPP_EXPORT void trim_left(std::string &s);

/// @brief trim white space at the end of string @a s in situ
CIFPP_EXPORT void trim_right(std::string &s);

/// @brief trim white space at both the start and the end of string @a s in situ
CIFPP_EXPORT void trim(std::string &s);

/// @brief return a string trimmed of white space at the start of string @a s
CIFPP_EXPORT std::string trim_left_copy(std::string_view s);

/// @brief return a string trimmed of white space at the end of string @a s
CIFPP_EXPORT std::string trim_right_copy(std::string_view s);

/// @brief return a string trimmed of white space at both the start and the end of string @a s
CIFPP_EXPORT std::string trim_copy(std::string_view s);

// To make life easier, we also define iless and iset using iequals

/// @brief an operator object you can use to compare strings ignoring their character case
CIFPP_EXPORT struct iless
{
	/// @brief return the result of icompare for @a a and @a b
	bool operator()(const std::string &a, const std::string &b) const
	{
		return icompare(a, b) < 0;
	}
};

/// iset is a std::set of std::string but with a comparator that
/// ignores character case.
CIFPP_EXPORT using iset = std::set<std::string, iless>;

// --------------------------------------------------------------------
// This really makes a difference, having our own tolower routines

/// @brief global list containing the lower case version of each ASCII character
CIFPP_EXPORT extern const uint8_t kCharToLowerMap[256];

/// @brief a very fast tolower implementation
CIFPP_EXPORT inline char tolower(int ch)
{
	return static_cast<char>(kCharToLowerMap[static_cast<uint8_t>(ch)]);
}

// --------------------------------------------------------------------

/// @brief return a tuple consisting of the category and item name for @a item_name
///
/// The category name is stripped of its leading underscore character.
///
/// If no dot character was found, the category name is empty. That's for
/// cif 1.0 formatted data.
///

CIFPP_EXPORT [[deprecated("use split_item_name instead")]]
std::tuple<std::string, std::string> split_tag_name(std::string_view item_name);

/// @brief return a tuple consisting of the category and item name for @a item_name
///
/// The category name is stripped of its leading underscore character.
///
/// If no dot character was found, the category name is empty. That's for
/// cif 1.0 formatted data.
///

CIFPP_EXPORT std::tuple<std::string, std::string> split_item_name(std::string_view item_name);

// --------------------------------------------------------------------

/// @brief generate a cif name, used e.g. to generate asym_id's
CIFPP_EXPORT std::string cif_id_for_number(int number);

// --------------------------------------------------------------------

/// @brief custom word wrapping routine.
///
/// Wrap the text in @a text based on a maximum line width @a width using
/// a dynamic programming approach to get the most efficient filling of
/// the space.
///
CIFPP_EXPORT std::vector<std::string> word_wrap(const std::string &text, std::size_t width);

// --------------------------------------------------------------------

/// @cond
// Code to select a version of from_chars that is implemented...

namespace detail
{
	template <class Default, class AlwaysVoid,
		template <class...> class Op, class... Args>
	struct detector : std::false_type
	{
		using type = Default;
	};

	template <class Default, template <class...> class Op, class... Args>
	struct detector<Default, std::void_t<Op<Args...>>, Op, Args...>
	    : std::true_type
	{
		using type = Op<Args...>;
	};

	struct nonesuch
	{
		nonesuch() = delete;
		~nonesuch() = delete;
		nonesuch(nonesuch const &) = delete;
		void operator=(nonesuch const &) = delete;
	};

	template <template <class...> class Op, class... Args>
	using is_detected = typename detail::detector<nonesuch, void, Op, Args...>;

	template <template <class...> class Op, class... Args>
	constexpr bool is_detected_v = is_detected<Op, Args...>::value;
} // namespace detail

CIFPP_EXPORT template <typename T>
using from_chars_function = decltype(std::from_chars(std::declval<const char *>(), std::declval<const char *>(), std::declval<T &>()));

CIFPP_EXPORT template <typename T>
struct std_charconv
{
	static std::from_chars_result from_chars(const char *a, const char *b, T &d)
	{
		return std::from_chars(a, b, d);
	}
};

CIFPP_EXPORT template <typename T, typename = void>
struct ff_charconv
{
	static std::from_chars_result from_chars(const char * /* a */, const char * /* b */, T & /* v */)
	{
		static_assert(not std::same_as<T, T>, "from_chars is not supported for this type");
		std::unreachable();
	}
};

CIFPP_EXPORT template <std::floating_point T>
struct ff_charconv<T>
{
	static std::from_chars_result from_chars(const char *a, const char *b, T &v);
};

CIFPP_EXPORT template <typename T>
using charconv = std::conditional_t<detail::is_detected_v<from_chars_function, T>, std_charconv<T>, ff_charconv<T>>;

CIFPP_EXPORT template <typename T>
constexpr auto from_chars(const char *s, const char *e, T &v)
{
	return charconv<T>::from_chars(s, e, v);
}

/// @endcond

} // namespace cif
