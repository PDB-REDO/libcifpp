/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2022 NKI/AVL, Netherlands Cancer Institute
 */

#ifndef CIFPP_CXX_MODULE
#include "cif++/cif++.hpp"

#include <cassert>
#include <exception>
#include <filesystem>
#include <istream>
#include <list>
#include <stdexcept>
#include <string_view>
#include <tuple>
#endif

namespace cif
{

bool file::is_valid() const
{
	bool result = not empty();

	for (bool first = true; auto &d : *this)
	{
		if (first)
		{
			result = d.is_valid() and result;
			first = false;
		}
		else if (d.get_validator() != nullptr)
			result = d.is_valid() and result;
	}

	if (result)
		result = validate_links();

	return result;
}

bool file::validate_links() const
{
	bool result = true;

	for (auto &db : *this)
		result = db.validate_links() and result;

	return result;
}

bool file::report_missing_links() const
{
	bool result = true;

	for (auto &db : *this)
		result = db.report_missing_links() and result;

	return result;
}

bool file::contains(std::string_view name) const
{
	return std::ranges::find_if(*this, [name](const datablock &db)
			   { return iequals(db.name(), name); }) != end();
}

datablock &file::operator[](std::string_view name)
{
	auto i = std::ranges::find_if(*this, [name](const datablock &c)
		{ return iequals(c.name(), name); });

	if (i != end())
		return *i;

	emplace_back(name);
	return back();
}

const datablock &file::operator[](std::string_view name) const
{
	static const datablock s_empty;
	auto i = std::ranges::find_if(*this, [name](const datablock &c)
		{ return iequals(c.name(), name); });
	return i == end() ? s_empty : *i;
}

std::tuple<file::iterator, bool> file::emplace(std::string_view name)
{
	bool is_new = true;

	auto i = begin();
	while (i != end())
	{
		if (iequals(name, i->name()))
		{
			is_new = false;
			break;
		}

		++i;
	}

	if (is_new)
		i = insert(end(), { name });

	assert(i != end());
	return std::make_tuple(i, is_new);
}

void file::load(const std::filesystem::path &p)
{
	cif::gzio::ifstream in(p);
	if (not in.is_open())
		throw std::runtime_error("Could not open file '" + p.string() + '\'');

	try
	{
		load(in);
	}
	catch (const std::exception &)
	{
		throw_with_nested(std::runtime_error("Error reading file '" + p.string() + '\''));
	}
}

void file::load(std::istream &is)
{
	parser p(is, *this);
	p.parse_file();
}

void file::save(const std::filesystem::path &p) const
{
	cif::gzio::ofstream outFile(p);
	if (not outFile.is_open())
		throw std::runtime_error(std::format("Could not open the file '{}' for writing", p.string()));
	save(outFile);
}

void file::save(std::ostream &os) const
{
	for (auto &db : *this)
		db.write(os);
}

} // namespace cif
