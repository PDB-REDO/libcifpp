/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2022 NKI/AVL, Netherlands Cancer Institute
 */

#ifndef CIFPP_CXX_MODULE
#include "cif++/cif++.hpp"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#endif

namespace cif
{

// item_value &row_handle::operator[](uint16_t item_ix)
// {
// 	return empty() or item_ix >= m_row->size() ? s_null_item : m_row->operator[](item_ix);
// }

// const item_value &row_handle::operator[](uint16_t item_ix) const
// {
// 	return empty() or item_ix >= m_row->size() ? s_null_item : m_row->operator[](item_ix);
// }

// item_value &row_handle::operator[](std::string_view item_name)
// {
// 	return operator[](get_item_ix(item_name));
// }

// const item_value &row_handle::operator[](std::string_view item_name) const
// {
// 	return operator[](get_item_ix(item_name));
// }

uint16_t row_handle::get_item_ix(std::string_view name) const
{
	if (not m_category)
		throw std::runtime_error("uninitialized row");

	return m_category->get_item_ix(name);
}

item_handle row_handle::operator[](std::string_view item_name)
{
	auto item_ix = get_item_ix(item_name);

	if (item_ix == m_category->get_item_count())
		return { *m_category, *m_row, item_name };

	return { *m_category, *m_row, item_ix };
}

std::string_view row_handle::get_item_name(uint16_t ix) const
{
	if (not m_category)
		throw std::runtime_error("uninitialized row");

	return m_category->get_item_name(ix);
}

int64_t row_handle::row_id() const noexcept
{
	return m_row ? m_row->get_row_id() : 0;
}

uint16_t const_row_handle::get_item_ix(std::string_view name) const
{
	if (not m_category)
		throw std::runtime_error("uninitialized row");

	return m_category->get_item_ix(name);
}

std::string_view const_row_handle::get_item_name(uint16_t ix) const
{
	if (not m_category)
		throw std::runtime_error("uninitialized row");

	return m_category->get_item_name(ix);
}

int64_t const_row_handle::row_id() const noexcept
{
	return m_row ? m_row->get_row_id() : 0;
}

// --------------------------------------------------------------------

void row_handle::assign(uint16_t item, const item_value &value, bool updateLinked, bool validate)
{
	if (not m_category)
		throw std::runtime_error("uninitialized row");

	m_category->update_value(m_row, item, value, updateLinked, validate);
}

uint16_t row_handle::add_item(std::string_view name)
{
	if (not m_category)
		throw std::runtime_error("uninitialized row");

	return m_category->add_item(name);
}

// --------------------------------------------------------------------

row_initializer::row_initializer(const_row_handle rh)
{
	if (not rh.m_category)
		throw std::runtime_error("uninitialized row");

	assert(rh.m_row);

	auto r = rh.get_row();
	auto &cat = *rh.m_category;

	for (uint16_t ix = 0; std::cmp_less(ix, r->size()); ++ix)
	{
		auto &i = r->operator[](ix);
		emplace_back(cat.get_item_name(ix), i);
	}
}

void row_initializer::set_value(std::string name, item_value value)
{
	for (auto &i : *this)
	{
		if (i.name() == name)
		{
			i.value(std::move(value));
			return;
		}
	}

	emplace_back(std::move(name), std::move(value));
}

void row_initializer::set_value_unless_present(std::string name, item_value value)
{
	if (std::ranges::find_if(*this, [name](auto &i)
			{ return i.name() == name; }) == end())
		emplace_back(std::move(name), std::move(value));
}

} // namespace cif
