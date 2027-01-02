/*-
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Copyright (c) 2020 NKI/AVL, Netherlands Cancer Institute
 */

#include "test-main.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <vector>

#if defined(_MSC_VER)
# pragma warning(disable : 5054) // warning C5054: operator '&': deprecated between enumerations of different types
# pragma warning(disable : 4127) // conditional expression is constant
#endif

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-but-set-variable"
#include <Eigen/Eigen>
#pragma clang diagnostic pop

#if CIFPP_CXX_MODULE
import cifpp;
#else
#include "cif++/cif++.hpp"
#include "cif++/symmetry.hpp"
#endif

// --------------------------------------------------------------------

cif::file operator""_cf(const char *text, std::size_t length)
{
	return cif::file(text, length);
}

// --------------------------------------------------------------------

// 3d tests

TEST_CASE("t1")
{
	// std::random_device rnd;
	// std::mt19937 gen(rnd());
	// std::uniform_real_distribution<float> dis(0, 1);

	// Quaternion q{ dis(gen), dis(gen), dis(gen), dis(gen) };
	// q = Normalize(q);

	// Quaternion q{ 0.1, 0.2, 0.3, 0.4 };
	cif::quaternion q{ 0.5, 0.5, 0.5, 0.5 };
	q = normalize(q);

	const auto &&[angle0, axis0] = cif::quaternion_to_angle_axis(q);

	std::vector<cif::point> p1{
		{ 16.979f, 13.301f, 44.555f },
		{ 18.150f, 13.525f, 43.680f },
		{ 18.656f, 14.966f, 43.784f },
		{ 17.890f, 15.889f, 44.078f },
		{ 17.678f, 13.270f, 42.255f },
		{ 16.248f, 13.734f, 42.347f },
		{ 15.762f, 13.216f, 43.724f }
	};

	auto p2 = p1;

	cif::center_points(p1);

	for (auto &p : p2)
		p.rotate(q);

	cif::center_points(p2);

	auto q2 = cif::align_points(p1, p2);

	const auto &&[angle, axis] = cif::quaternion_to_angle_axis(q2);

	CHECK_THAT(std::fmod(360 + angle, 360), Catch::Matchers::WithinRel(std::fmod(360 - angle0, 360), 0.01));

	for (auto &p : p1)
		p.rotate(q2);

	auto rmsd = cif::RMSd(p1, p2);

	REQUIRE(rmsd < 1e-5);

	// std::cout << "rmsd: " << RMSd(p1, p2) << '\n';
}

TEST_CASE("t2")
{
	cif::point p[] = {
		{ 1, 1, 0 },
		{ 2, 1, 0 },
		{ 1, 2, 0 }
	};

	cif::point xp = cif::cross_product(p[1] - p[0], p[2] - p[0]);

	auto q = cif::construct_from_angle_axis(45, xp);

	auto &&[angle, axis] = cif::quaternion_to_angle_axis(q);

	CHECK_THAT(angle, Catch::Matchers::WithinRel(45.f, 0.01f));
}

TEST_CASE("t3")
{
	cif::point p[] = {
		{ 1, 1, 0 },
		{ 2, 1, 0 },
		{ 1, 2, 0 }
	};

	cif::point xp = cif::cross_product(p[1] - p[0], p[2] - p[0]);

	auto q = cif::construct_from_angle_axis(45, xp);

	auto v = p[1];
	v -= p[0];
	v.rotate(q);
	v += p[0];

	// std::cout << v << '\n';

	double a = cif::angle(v, p[0], p[1]);

	CHECK_THAT(a, Catch::Matchers::WithinRel(45.f, 0.01f));
}

TEST_CASE("dh_q_0")
{
	cif::point axis(1, 0, 0);

	cif::point p(1, 1, 0);

	cif::point t[3] = {
		{ 0, 1, 0 },
		{ 0, 0, 0 },
		{ 1, 0, 0 }
	};

	auto a = cif::dihedral_angle(t[0], t[1], t[2], p);
	CHECK_THAT(a, Catch::Matchers::WithinRel(0.f, 0.01f));

	auto q = cif::construct_from_angle_axis(90, axis);

	p.rotate(q);

	REQUIRE(std::abs(p.m_x - 1.f) < 0.01f);
	REQUIRE(std::abs(p.m_y - 0.f) < 0.01f);
	REQUIRE(std::abs(p.m_z - 1.f) < 0.01f);

	a = cif::dihedral_angle(t[0], t[1], t[2], p);
	REQUIRE(std::abs(a - 90.f) < 0.01f);

	q = cif::construct_from_angle_axis(-90, axis);

	p.rotate(q);

	REQUIRE(std::abs(p.m_x - 1.f) < 0.01f);
	REQUIRE(std::abs(p.m_y - 1.f) < 0.01f);
	REQUIRE(std::abs(p.m_z - 0.f) < 0.01f);

	a = cif::dihedral_angle(t[0], t[1], t[2], p);
	REQUIRE(std::abs(a - 0.f) < 0.01f);
}

TEST_CASE("dh_q_1")
{
	struct
	{
		float angle;
		cif::point pts[4];
	} tests[] = {
		{ -97.5f,
			{ { 68.8649979f, -7.34800005f, 54.3769989f },
				{ 68.1350021f, -8.18700027f, 53.6489983f },
				{ 68.7760239f, -9.07335377f, 52.7140236f },
				{ 68.9000015f, -10.3944235f, 53.2217026f } } },
		{ 80.3f,
			{ { 0.304512024f, 0.531184196f, 2.25860214f },
				{ 0.956512451f, 0.0321846008f, 1.07460022f },
				{ 0, 0, 0 },
				{ 0.21336633f, -1.09552193f, -0.878999829f } } },
		{ -97.5f,
			{ { 0.088973999f, 1.72535372f, 1.66297531f },
				{ -0.641021729f, 0.886353493f, 0.93497467f },
				{ 0, 0, 0 },
				{ 1.29433727f, -0.395142615f, 0.432300746f } } },
		{ -97.5f,
			{
				{ 0.088973999f, 1.72535372f, 1.66297531f },
				{ -0.641021729f, 0.886353493f, 0.93497467f },
				{ 0, 0, 0 },
				{ 1.33983064f, 0.384027064f, -0.275154471f },

			} }
	};

	for (auto &&[angle, pts] : tests)
	{
		auto q = cif::construct_for_dihedral_angle(pts[0], pts[1], pts[2], pts[3], angle, 1);

		pts[3].rotate(q, pts[2]);

		auto dh = cif::dihedral_angle(pts[0], pts[1], pts[2], pts[3]);
		CHECK_THAT(dh, Catch::Matchers::WithinRel(angle, 0.1f));
	}
}

// TEST_CASE("m2q_1")
// {
// 	for (std::size_t i = 0; i < cif::kSymopNrTableSize; ++i)
// 	{
// 		auto d = cif::kSymopNrTable[i].symop().data();

// 		Eigen::Matrix3f rot;

// 		rot << d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7], d[8];

// 		if (rot * rot.transpose() == Eigen::Matrix3f::Identity() and rot.determinant() == 1)
// 		{
// 			Eigen::Quaternionf qe(rot);
// 			auto q = normalize(cif::quaternion{ qe.w(), qe.x(), qe.y(), qe.z() });

// 			cif::point p1{ 1, 1, 1 };
// 			cif::point p2 = p1;
// 			p2.rotate(q);

// 			auto p3 = rot * Eigen::Vector3f{ p1.m_x, p1.m_y, p1.m_z };

// 			CHECK_THAT(p2.m_x, Catch::Matchers::WithinRel(p3[0], 0.01f));
// 			CHECK_THAT(p2.m_y, Catch::Matchers::WithinRel(p3[1], 0.01f));
// 			CHECK_THAT(p2.m_z, Catch::Matchers::WithinRel(p3[2], 0.01f));
// 		}
// 	}
// }

// --------------------------------------------------------------------

TEST_CASE("symm_1")
{
	cif::cell c(10, 10, 10);

	cif::point p{ 1, 1, 1 };

	cif::point f = fractional(p, c);

	CHECK_THAT(f.m_x, Catch::Matchers::WithinRel(0.1f, 0.01f));
	CHECK_THAT(f.m_y, Catch::Matchers::WithinRel(0.1f, 0.01f));
	CHECK_THAT(f.m_z, Catch::Matchers::WithinRel(0.1f, 0.01f));

	cif::point o = orthogonal(f, c);

	CHECK_THAT(o.m_x, Catch::Matchers::WithinRel(1.f, 0.01f));
	CHECK_THAT(o.m_y, Catch::Matchers::WithinRel(1.f, 0.01f));
	CHECK_THAT(o.m_z, Catch::Matchers::WithinRel(1.f, 0.01f));
}

TEST_CASE("symm_triclinic")
{
	// Regression test for the orthogonalization of triclinic cells.
	// The y-component of the c axis must be c (cos alpha - cos beta cos gamma) / sin gamma.
	// A sign error there breaks the metric (b.c != |b||c| cos alpha) and hence all distances.

	cif::cell c(42.f, 51.f, 63.f, 74.f, 83.f, 91.f);

	auto M = c.get_orthogonal_matrix();

	// the columns of the orthogonalization matrix are the lattice vectors,
	// with a along the x axis and b in the xy plane
	cif::point a{ M(0, 0), M(1, 0), M(2, 0) };
	cif::point b{ M(0, 1), M(1, 1), M(2, 1) };
	cif::point cc{ M(0, 2), M(1, 2), M(2, 2) };

	CHECK_THAT(a.m_y, Catch::Matchers::WithinAbs(0.f, 0.0001f));
	CHECK_THAT(a.m_z, Catch::Matchers::WithinAbs(0.f, 0.0001f));
	CHECK_THAT(b.m_z, Catch::Matchers::WithinAbs(0.f, 0.0001f));

	auto dot = [](cif::point p, cif::point q) { return p.m_x * q.m_x + p.m_y * q.m_y + p.m_z * q.m_z; };
	auto len = [&](cif::point p) { return std::sqrt(dot(p, p)); };

	const auto pi = std::numbers::pi_v<float>;
	CHECK_THAT(dot(a, b) / (len(a) * len(b)), Catch::Matchers::WithinRel(std::cos(91.f * pi / 180.f), 0.0001f));
	CHECK_THAT(dot(a, cc) / (len(a) * len(cc)), Catch::Matchers::WithinRel(std::cos(83.f * pi / 180.f), 0.0001f));
	CHECK_THAT(dot(b, cc) / (len(b) * len(cc)), Catch::Matchers::WithinRel(std::cos(74.f * pi / 180.f), 0.0001f));

	// a distance computed in orthogonal coordinates must match the distance
	// obtained from the metric tensor
	const float alpha = 74.f * pi / 180.f;
	const float beta = 83.f * pi / 180.f;
	const float gamma = 91.f * pi / 180.f;

	cif::point f1{ 0.12f, 0.34f, 0.56f };
	cif::point f2{ 0.55f, 0.21f, 0.09f };

	float df = f1.m_x - f2.m_x, dy = f1.m_y - f2.m_y, dz = f1.m_z - f2.m_z;
	float metric = 42.f * 42.f * df * df + 51.f * 51.f * dy * dy + 63.f * 63.f * dz * dz
		+ 2.f * 42.f * 51.f * std::cos(gamma) * df * dy
		+ 2.f * 42.f * 63.f * std::cos(beta) * df * dz
		+ 2.f * 51.f * 63.f * std::cos(alpha) * dy * dz;

	float d_orth = distance(orthogonal(f1, c), orthogonal(f2, c));

	CHECK_THAT(d_orth, Catch::Matchers::WithinRel(std::sqrt(metric), 0.0001f));
}

TEST_CASE("symm_2")
{
	using namespace cif::literals;

	auto symop = "1_555"_symop;

	REQUIRE(symop.is_identity() == true);
}

TEST_CASE("symm_3")
{
	using namespace cif::literals;

	cif::spacegroup sg(18);

	REQUIRE(sg.size() == 4UL);
	REQUIRE(sg.get_name() == "P 21 21 2");
}

TEST_CASE("symm_invalid_nr")
{
	CHECK_THROWS_AS(cif::spacegroup(0), std::runtime_error);
	CHECK_THROWS_AS(cif::spacegroup(231), std::runtime_error);
	CHECK_THROWS_AS(cif::spacegroup(6000), std::runtime_error);
	CHECK_NOTHROW(cif::spacegroup(18));
}

TEST_CASE("symm_4")
{
	using namespace cif::literals;

	// based on 2b8h
	auto sg = cif::spacegroup(154); // p 32 2 1
	auto c = cif::cell(107.516f, 107.516f, 338.487f, 90.00f, 90.00f, 120.00f);

	cif::point a{ -8.688f, 79.351f, 10.439f };  // O6 NAG A 500
	cif::point b{ -35.356f, 33.693f, -3.236f }; // CG2 THR D 400
	cif::point sb(-6.916f, 79.34f, 3.236f);     // 4_565 copy of b

	CHECK_THAT(distance(a, sg(a, c, "1_455"_symop)), Catch::Matchers::WithinRel(static_cast<float>(c.get_a()), 0.01f));
	CHECK_THAT(distance(a, sg(a, c, "1_545"_symop)), Catch::Matchers::WithinRel(static_cast<float>(c.get_b()), 0.01f));
	CHECK_THAT(distance(a, sg(a, c, "1_554"_symop)), Catch::Matchers::WithinRel(static_cast<float>(c.get_c()), 0.01f));

	auto sb2 = sg(b, c, "4_565"_symop);
	CHECK_THAT(sb.m_x, Catch::Matchers::WithinRel(sb2.m_x, 0.01f));
	CHECK_THAT(sb.m_y, Catch::Matchers::WithinRel(sb2.m_y, 0.01f));
	CHECK_THAT(sb.m_z, Catch::Matchers::WithinRel(sb2.m_z, 0.01f));

	CHECK_THAT(distance(a, sb2), Catch::Matchers::WithinRel(7.42f, 0.01f));
}

// --------------------------------------------------------------------

TEST_CASE("symm_2bi3_1")
{
	cif::file f(gTestDir / "2bi3.cif.gz");
	f.front().set_validator(cif::validator_factory::instance().get("mmcif_pdbx.dic"));

	auto &db = f.front();
	cif::mm::structure s(db);

	cif::crystal c(db);

	auto struct_conn = db["struct_conn"];
	for (const auto &[asym1, seqid1, authseqid1, atomid1, symm1,
			 asym2, seqid2, authseqid2, atomid2, symm2,
			 dist] : struct_conn.find<std::string, int, std::string, std::string, std::string,
			 std::string, int, std::string, std::string, std::string,
			 float>(
			 cif::key("ptnr1_symmetry") != "1_555" or cif::key("ptnr2_symmetry") != "1_555",
			 "ptnr1_label_asym_id", "ptnr1_label_seq_id", "ptnr1_auth_seq_id", "ptnr1_label_atom_id", "ptnr1_symmetry",
			 "ptnr2_label_asym_id", "ptnr2_label_seq_id", "ptnr2_auth_seq_id", "ptnr2_label_atom_id", "ptnr2_symmetry",
			 "pdbx_dist_value"))
	{
		auto &r1 = s.get_residue(asym1, seqid1, authseqid1);
		auto &r2 = s.get_residue(asym2, seqid2, authseqid2);

		auto a1 = r1.get_atom_by_atom_id(atomid1);
		auto a2 = r2.get_atom_by_atom_id(atomid2);

		auto sa1 = c.symmetry_copy(a1.get_location(), cif::sym_op(symm1));
		auto sa2 = c.symmetry_copy(a2.get_location(), cif::sym_op(symm2));

		CHECK_THAT(cif::distance(sa1, sa2), Catch::Matchers::WithinAbs(dist, 0.5f));

		auto pa1 = a1.get_location();

		const auto &[d, p, so] = c.closest_symmetry_copy(pa1, a2.get_location());

		CHECK_THAT(p.m_x, Catch::Matchers::WithinAbs(sa2.m_x, 0.5f));
		CHECK_THAT(p.m_y, Catch::Matchers::WithinAbs(sa2.m_y, 0.5f));
		CHECK_THAT(p.m_z, Catch::Matchers::WithinAbs(sa2.m_z, 0.5f));

		CHECK_THAT(d, Catch::Matchers::WithinAbs(dist, 0.5f));
		REQUIRE(so.string() == symm2);
	}
}

TEST_CASE("symm_2bi3_1a")
{
	using namespace cif::literals;

	cif::file f(gTestDir / "2bi3.cif.gz");
	f.front().set_validator(cif::validator_factory::instance().get("mmcif_pdbx.dic"));

	auto &db = f.front();

	cif::crystal c(db);
	auto struct_conn = db["struct_conn"];
	auto atom_site = db["atom_site"];

	for (const auto &[asym1, seqid1, authseqid1, atomid1, symm1,
			 asym2, seqid2, authseqid2, atomid2, symm2,
			 dist] : struct_conn.find<std::string, std::optional<int>, std::string, std::string, std::string,
			 std::string, std::optional<int>, std::string, std::string, std::string,
			 float>(
			 cif::key("ptnr1_symmetry") != "1_555" or cif::key("ptnr2_symmetry") != "1_555",
			 "ptnr1_label_asym_id", "ptnr1_label_seq_id", "ptnr1_auth_seq_id", "ptnr1_label_atom_id", "ptnr1_symmetry",
			 "ptnr2_label_asym_id", "ptnr2_label_seq_id", "ptnr2_auth_seq_id", "ptnr2_label_atom_id", "ptnr2_symmetry",
			 "pdbx_dist_value"))
	{
		cif::point p1 = atom_site.find1<float, float, float>(
			"label_asym_id"_key == asym1 and "label_seq_id"_key == seqid1 and "auth_seq_id"_key == authseqid1 and "label_atom_id"_key == atomid1,
			"cartn_x", "cartn_y", "cartn_z");
		cif::point p2 = atom_site.find1<float, float, float>(
			"label_asym_id"_key == asym2 and "label_seq_id"_key == seqid2 and "auth_seq_id"_key == authseqid2 and "label_atom_id"_key == atomid2,
			"cartn_x", "cartn_y", "cartn_z");

		auto sa1 = c.symmetry_copy(p1, cif::sym_op(symm1));
		auto sa2 = c.symmetry_copy(p2, cif::sym_op(symm2));

		CHECK_THAT(cif::distance(sa1, sa2), Catch::Matchers::WithinAbs(dist, 0.5f));

		const auto &[d, p, so] = c.closest_symmetry_copy(p1, p2);

		CHECK_THAT(p.m_x, Catch::Matchers::WithinAbs(sa2.m_x, 0.5f));
		CHECK_THAT(p.m_y, Catch::Matchers::WithinAbs(sa2.m_y, 0.5f));
		CHECK_THAT(p.m_z, Catch::Matchers::WithinAbs(sa2.m_z, 0.5f));

		CHECK_THAT(d, Catch::Matchers::WithinAbs(dist, 0.5f));
		REQUIRE(so.string() == symm2);
	}
}

TEST_CASE("symm_3bwh_1")
{
	cif::file f(gTestDir / "3bwh.cif.gz");
	f.front().set_validator(cif::validator_factory::instance().get("mmcif_pdbx.dic"));

	auto &db = f.front();

	cif::crystal c(db);
	cif::mm::structure s(db);

	for (const auto& a1 : s.atoms())
	{
		for (const auto& a2 : s.atoms())
		{
			if (a1 == a2)
				continue;

			const auto &[d, p, so] = c.closest_symmetry_copy(a1.get_location(), a2.get_location());

			CHECK_THAT(d, Catch::Matchers::WithinAbs(distance(a1.get_location(), p), 0.5f));
		}
	}
}

TEST_CASE("symm_476d")
{
	cif::file f(gTestDir / "476d.cif.gz");
	f.front().set_validator(cif::validator_factory::instance().get("mmcif_pdbx.dic"));

	auto &db = f.front();
	cif::mm::structure s(db);

	cif::crystal c(db);

	auto struct_conn = db["struct_conn"];
	for (const auto &[asym1, seqid1, authseqid1, atomid1, symm1,
			 asym2, seqid2, authseqid2, atomid2, symm2,
			 dist] : struct_conn.find<std::string, int, std::string, std::string, std::string,
			 std::string, int, std::string, std::string, std::string,
			 float>(
			 cif::key("ptnr1_symmetry") != "1_555" or cif::key("ptnr2_symmetry") != "1_555",
			 "ptnr1_label_asym_id", "ptnr1_label_seq_id", "ptnr1_auth_seq_id", "ptnr1_label_atom_id", "ptnr1_symmetry",
			 "ptnr2_label_asym_id", "ptnr2_label_seq_id", "ptnr2_auth_seq_id", "ptnr2_label_atom_id", "ptnr2_symmetry",
			 "pdbx_dist_value"))
	{
		auto &r1 = s.get_residue(asym1, seqid1, authseqid1);
		auto &r2 = s.get_residue(asym2, seqid2, authseqid2);

		auto a1 = r1.get_atom_by_atom_id(atomid1);
		auto a2 = r2.get_atom_by_atom_id(atomid2);

		auto p1 = a1.get_location();
		auto p2 = a2.get_location();

		cif::sym_op so1(symm1);
		cif::sym_op so2(symm2);

		auto sa1 = c.symmetry_copy(p1, so1);
		auto sa2 = c.symmetry_copy(p2, so2);

		CHECK_THAT(cif::distance(sa1, sa2), Catch::Matchers::WithinAbs(dist, 0.01f));
	}
}

TEST_CASE("symm-P_32_2_1_a")
{
	cif::cell c{ 80, 80, 120, 90, 90, 120 };
	cif::spacegroup sg{ 154 };

	cif::crystal crystal{ c, sg };

	cif::point a{ 1, 90, 1 };
	cif::point p1{ 2, 2, 2 };

	auto d = distance(a, p1);

	auto [d2, p, so] = crystal.closest_symmetry_copy(a, p1);

	// std::cout << "d: " << d2 << " p: " << p << " so: " << so.string() << '\n';

	auto p2 = crystal.symmetry_copy(p1, so);
	auto d3 = distance(p2, a);

	CHECK_THAT(cif::distance(p2, p), Catch::Matchers::WithinAbs(0.f, 0.01f));
	CHECK_THAT(d3, Catch::Matchers::WithinAbs(d2, 0.01f));

	CHECK(d2 <= d);
}

TEST_CASE("symm-P_32_2_1")
{
	cif::cell c{ 82.162, 82.162, 135.202, 90, 90, 120 };
	cif::spacegroup sg{ 154 };

	cif::crystal crystal{ c, sg };

	cif::point a{ 1.73727,89.1813,11.1388 };
	cif::point p1{ -8.98574, 50.3861, -11.6447 };

	auto d = distance(a, p1);

	auto [d2, p, so] = crystal.closest_symmetry_copy(a, p1);

	// std::cout << "d: " << d2 << " p: " << p << " so: " << so.string() << '\n';

	auto p2 = crystal.symmetry_copy(p1, so);
	auto d3 = distance(p2, a);

	CHECK_THAT(cif::distance(p2, p), Catch::Matchers::WithinAbs(0.f, 0.01f));
	CHECK_THAT(d3, Catch::Matchers::WithinAbs(d2, 0.01f));

	CHECK(d2 <= d);
}

TEST_CASE("volume_3bwh_1")
{
	cif::file f(gTestDir / "1juh.cif.gz");
	f.front().set_validator(cif::validator_factory::instance().get("mmcif_pdbx.dic"));

	auto &db = f.front();

	cif::crystal c(db);

	CHECK_THAT(c.get_cell().get_volume(), Catch::Matchers::WithinRel(741009.625f, 0.01f));
}

// --------------------------------------------------------------------

TEST_CASE("smallest_sphere-1")
{
	std::vector<cif::point> pts{
		{ 0.9295, 4.9006, 46.9706 },
		{ -0.1215, 5.5936, 46.0726 },
		{ -0.7975, 4.7046, 45.0796 },
		{ -1.4875, 3.5486, 45.7196 },
		{ -0.6535, 2.8816, 46.8186 },
		{ 0.3825, 3.5156, 47.4496 },
		{ 1.1995, 2.9206, 48.5286 },
		{ 0.8255, 2.0466, 49.4716 },
		{ 1.6625, 1.5036, 50.5176 },
		{ 1.1165, 0.6056, 51.3626 },
		{ 1.8325, -0.0064, 52.4656 },
		{ 1.1945, -0.9044, 53.2216 },
		{ 1.8135, -1.5534, 54.3566 },
		{ 1.0925, -2.4574, 55.0656 },
		{ 1.5205, -3.2204, 56.2476 },
		{ 1.1955, 5.8066, 48.1796 },
		{ 2.2495, 4.6896, 46.1796 },
		{ -1.2515, 1.5186, 47.1786 },
		{ 3.1385, 1.9106, 50.6166 },
		{ 3.2605, -1.1834, 54.7206 },
		{ 2.5975, -3.8554, 56.2096 },
		{ 0.7975, -3.2184, 57.2686 }
	};

	for (int i = 0; i < 1000; ++i)
	{
		auto [c, r] = cif::smallest_sphere_around_points(pts);
		CHECK_THAT(cif::distance(c, cif::point{ 0, 0.743099928, 51.1741028 }), Catch::Matchers::WithinAbs(0.f, 0.01f));
		CHECK_THAT(r, Catch::Matchers::WithinAbs(7.31248331f, 0.01f));
	}
}

TEST_CASE("geometry_input_validation")
{
	const std::vector<cif::point> empty;
	const std::vector<cif::point> one{ { 1, 2, 3 } };
	const std::vector<cif::point> two{ { 1, 2, 3 }, { 4, 5, 6 } };

	CHECK_THROWS_AS(cif::centroid(empty), std::invalid_argument);
	CHECK_THROWS_AS(cif::RMSd(empty, empty), std::invalid_argument);
	CHECK_THROWS_AS(cif::align_points(empty, empty), std::invalid_argument);

	CHECK_THROWS_AS(cif::RMSd(one, two), std::invalid_argument);
	CHECK_THROWS_AS(cif::align_points(one, two), std::invalid_argument);

	std::vector<cif::point> empty_points;
	CHECK_THROWS_AS(cif::center_points(empty_points), std::invalid_argument);

	// Valid input must keep working.
	auto c = cif::centroid(one);
	CHECK(c.m_x == 1);
	CHECK(c.m_y == 2);
	CHECK(c.m_z == 3);

	std::vector<cif::point> centered = one;
	auto offset = cif::center_points(centered);
	CHECK(offset.m_x == 1);
	CHECK(centered.front().m_x == 0);

	CHECK(cif::RMSd(one, one) == 0);
	CHECK(cif::RMSd(two, two) == 0);

	// An empty set of points produces an empty sphere instead of reading past
	// the end of the input.
	auto [c1, r1] = cif::smallest_sphere_around_points({});
	CHECK(c1.m_x == 0);
	CHECK(c1.m_y == 0);
	CHECK(c1.m_z == 0);
	CHECK(r1 == 0);

	// auto [c2, r2] = cif::smallest_sphere_around_all_points({}, {});
	// CHECK(c2.m_x == 0);
	// CHECK(c2.m_y == 0);
	// CHECK(c2.m_z == 0);
	// CHECK(r2 == 0);
}

TEST_CASE("spatial_index-empty")
{
	const std::vector<cif::point> empty;
	auto identity = [](const cif::point &p) { return p; };

	cif::spatial_index<cif::point, decltype(identity)> index(empty, identity);

	CHECK(index.nearby({ 0, 0, 0 }, 10).empty());
	CHECK(index.nearby({ 0, 0, 0 }, 0).empty());
	CHECK(index.nearby({ 0, 0, 0 }, -1).empty());
}

TEST_CASE("spatial_index-basic")
{
	const std::vector<cif::point> points{
		{ 0, 0, 0 },
		{ 1, 0, 0 },
		{ 0, 2, 0 },
		{ 0, 0, 3 },
		{ 10, 10, 10 },
		{ 1, 0, 0 },
	};

	auto identity = [](const cif::point &p) { return p; };
	cif::spatial_index<cif::point, decltype(identity)> index(points, identity);

	// static_assert(not std::is_copy_constructible_v<decltype(index)>);
	// static_assert(not std::is_copy_assignable_v<decltype(index)>);

	auto ids = [&points](const std::vector<const cif::point *> &found)
	{
		std::vector<std::size_t> result;
		for (auto *p : found)
			result.push_back(static_cast<std::size_t>(p - points.data()));
		std::sort(result.begin(), result.end());
		return result;
	};

	// A query point at an indexed element includes that element at distance 0.
	CHECK((ids(index.nearby({ 0, 0, 0 }, 0)) == std::vector<std::size_t>{ 0 }));

	// Duplicate locations are all returned.
	CHECK((ids(index.nearby({ 1, 0, 0 }, 0)) == std::vector<std::size_t>{ 1, 5 }));

	// Boundary distances are inclusive.
	CHECK((ids(index.nearby({ 0, 0, 0 }, 1)) == std::vector<std::size_t>{ 0, 1, 5 }));
	CHECK((ids(index.nearby({ 0, 0, 0 }, 2)) == std::vector<std::size_t>{ 0, 1, 2, 5 }));
	CHECK((ids(index.nearby({ 0, 0, 0 }, 3)) == std::vector<std::size_t>{ 0, 1, 2, 3, 5 }));
	CHECK((ids(index.nearby({ 0, 0, 0 }, 17.4f)) == std::vector<std::size_t>{ 0, 1, 2, 3, 4, 5 }));
	CHECK((ids(index.nearby({ 0, 0, 0 }, 17.3f)) == std::vector<std::size_t>{ 0, 1, 2, 3, 5 }));

	// Negative distances match no elements, even at an exact location.
	CHECK(index.nearby({ 1, 0, 0 }, -1).empty());

	// Returned pointers refer to the indexed vector's elements.
	const auto found = index.nearby({ 10, 10, 10 }, 0);
	REQUIRE(found.size() == 1);
	CHECK(found.front() == &points[4]);
}

TEST_CASE("spatial_index-projection")
{
	struct atom
	{
		int id;
		cif::point location;
	};

	const std::vector<atom> atoms{
		{ 1, { 0, 0, 0 } },
		{ 2, { 1, 1, 1 } },
		{ 3, { 2, 2, 2 } },
		{ 4, { 3, 3, 3 } },
	};

	auto project = [](const atom &a) { return a.location; };
	cif::spatial_index<atom, decltype(project)> index(atoms, project);

	const auto found = index.nearby({ 1, 1, 1 }, 1.8f);
	REQUIRE(found.size() == 3);

	std::vector<int> ids;
	for (auto *a : found)
		ids.push_back(a->id);
	std::sort(ids.begin(), ids.end());

	CHECK(ids == std::vector<int>{ 1, 2, 3 });
}

TEST_CASE("spatial_index-matches-brute_force")
{
	std::mt19937 rng(12345);
	std::uniform_real_distribution<float> dist(-20.f, 20.f);

	std::vector<cif::point> points;
	for (int i = 0; i < 250; ++i)
		points.emplace_back(dist(rng), dist(rng), dist(rng));

	auto identity = [](const cif::point &p) { return p; };
	cif::spatial_index<cif::point, decltype(identity)> index(points, identity);

	auto ids = [](const std::vector<const cif::point *> &found, const std::vector<cif::point> &data)
	{
		std::vector<std::size_t> result;
		for (auto *p : found)
			result.push_back(static_cast<std::size_t>(p - data.data()));
		std::sort(result.begin(), result.end());
		return result;
	};

	for (int q = 0; q < 50; ++q)
	{
		const cif::point query{ dist(rng), dist(rng), dist(rng) };
		const float radius = (q % 5 == 0) ? 0.f : std::abs(dist(rng));

		std::vector<std::size_t> expected;
		for (std::size_t i = 0; i < points.size(); ++i)
		{
			if (cif::distance(query, points[i]) <= radius)
				expected.push_back(i);
		}

		CHECK(ids(index.nearby(query, radius), points) == expected);
	}
}

TEST_CASE("cell-empty-datablock")
{
	cif::datablock db("test");

	// The datablock has no cell category at all.
	CHECK_THROWS_AS(cif::cell(db), std::runtime_error);

	// The category exists but contains no rows.
	db["cell"];
	CHECK_THROWS_AS(cif::cell(db), std::runtime_error);
}

TEST_CASE("cell-invalid-geometry")
{
	CHECK_THROWS_AS(cif::cell(10, 10, 10, 90, 90, 0), std::invalid_argument);
	CHECK_THROWS_AS(cif::cell(10, 10, 10, 90, 90, 180), std::invalid_argument);
	CHECK_THROWS_AS(cif::cell(0, 10, 10, 90, 90, 90), std::invalid_argument);
	CHECK_THROWS_AS(cif::cell(10, -1, 10, 90, 90, 90), std::invalid_argument);
	CHECK_THROWS_AS(cif::cell(10, 10, 10, 30, 30, 120), std::invalid_argument);
	CHECK_THROWS_AS(cif::cell(10, 10, 10, std::numeric_limits<float>::quiet_NaN(), 90, 90), std::invalid_argument);

	CHECK_NOTHROW(cif::cell(10, 10, 12, 80, 95, 110));

	cif::cell c(10, 10, 10, 90, 90, 90);
	CHECK_THAT(c.get_volume(), Catch::Matchers::WithinRel(1000.0f, 1e-5f));
}

TEST_CASE("transformation-near-rotation")
{
	// A small floating-point deviation from orthogonality must still be
	// accepted, so the quaternion path normalizes the rotation.
	cif::matrix3x3<float> r = cif::identity_matrix(3);
	r(0, 0) = 1.00001f;

	cif::transformation t(r, {});
	auto p = t(cif::point{ 1, 0, 0 });

	CHECK_THAT(p.m_x, Catch::Matchers::WithinAbs(1.0f, 1e-6f));
	CHECK_THAT(p.m_y, Catch::Matchers::WithinAbs(0.0f, 1e-6f));
	CHECK_THAT(p.m_z, Catch::Matchers::WithinAbs(0.0f, 1e-6f));
}
