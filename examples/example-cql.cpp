/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2026 NKI/AVL, Netherlands Cancer Institute
 */

#include <filesystem>
#include <iostream>

#if CIFPP_CXX_MODULE
import cifpp;
#else
#include <cif++/cif++.hpp>
#endif

int main(int argc, char *argv[])
{
	if (argc != 2)
	{
		std::cerr << "Usage: example <inputfile>\n";
		exit(1);
	}

	try
	{
		cif::file file(argv[1]);

		if (file.empty())
		{
			std::cerr << "Empty file\n";
			exit(1);
		}

		auto &db = file.front();
		cif::cql::connection c(db);
		cif::cql::transaction tx(c);

		auto N = tx.exec("SELECT COUNT(*) FROM atom_site").one_field().get<std::size_t>();
		auto M = tx.exec("SELECT COUNT(*) FROM atom_site WHERE label_atom_id = 'OXT'").one_field().get<std::size_t>();

		std::cout << "File contains " << N << " atoms of which " << M << (M == 1 ? " is" : " are") << " OXT\n"
		          << "residues with an OXT are:\n";

		for (const auto &[asym, comp, seqnr] : tx.stream<std::string, std::string, int>(
				 "SELECT label_asym_id, label_comp_id, label_seq_id FROM atom_site WHERE label_atom_id = 'OXT'"))
		{
			std::cout << asym << ' ' << comp << ' ' << seqnr << '\n';
		}
	}
	catch (const std::exception &ex)
	{
		std::cerr << "Exception: {}" << ex.what() << '\n';
		return 1;
	}

	return 0;
}
