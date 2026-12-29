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

/// @file cif++/cif++.hpp
///
/// Convenience header that includes all public headers of the libcifpp library.
///

#pragma once

// IWYU pragma: begin_exports
#if defined(CIFPP_CXX_MODULE)
# if not defined(CIFPP_BUILDING_MODULE)
#  error "CIF++ classic headers cannot be included directly when CIFPP_CXX_MODULE is defined; use 'import cifpp;' instead"
# endif
#else
# include "cif++/atom_type.hpp"
# include "cif++/category.hpp"
# include "cif++/compound.hpp"
# include "cif++/condition.hpp"
# include "cif++/cql.hpp"
# include "cif++/datablock.hpp"
# include "cif++/dictionary_parser.hpp"
# include "cif++/export.hpp"
# include "cif++/file.hpp"
# include "cif++/format.hpp"
# include "cif++/gzio.hpp"
# include "cif++/item.hpp"
# include "cif++/iterator.hpp"
# include "cif++/matrix.hpp"
# include "cif++/model.hpp"
# include "cif++/parser.hpp"
# include "cif++/pdb.hpp"
# include "cif++/point.hpp"
# include "cif++/row.hpp"
# include "cif++/symmetry.hpp"
# include "cif++/text.hpp"
# include "cif++/utilities.hpp"
# include "cif++/validate.hpp"
#endif
// IWYU pragma: end_exports
