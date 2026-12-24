#!/usr/bin/env python3
"""Tests for refhash.py: which references an edit to generate.py restales.

Standard library only, like check_staleness.py; registered as the ctest
terco/check_refhash. Each test edits a copy of the real generate.py text,
re-parses it, and compares every CASES entry's code digest against the
unedited one.

    python3 test/pyscf_refs/test_refhash.py
"""
from __future__ import annotations

import ast
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import refhash  # noqa: E402

SOURCE = (HERE / "generate.py").read_text()
BASE = refhash.Generator(SOURCE)
BASE_DIGESTS = {c: BASE.code_digest(c) for c in BASE.cases}


def restaled(source: str) -> set[str]:
    gen = refhash.Generator(source)
    assert set(gen.cases) == set(BASE.cases)
    return {c for c in gen.cases if gen.code_digest(c) != BASE_DIGESTS[c]}


def edit_once(source: str, old: str, new: str) -> str:
    assert source.count(old) == 1, f"expected exactly one {old!r} in generate.py"
    return source.replace(old, new)


def body_line(source: str, func: str) -> str:
    """The first line of `func`'s body after its docstring, as written."""
    for node in ast.parse(source).body:
        if isinstance(node, ast.FunctionDef) and node.name == func:
            stmt = node.body[1] if ast.get_docstring(node) else node.body[0]
            return source.splitlines(keepends=True)[stmt.lineno - 1]
    raise AssertionError(f"no def {func} in generate.py")


class RestaleTests(unittest.TestCase):

    def test_unedited_restales_nothing(self):
        self.assertEqual(restaled(SOURCE), set())

    def test_generator_body_restales_only_its_case(self):
        line = body_line(SOURCE, "gen_scf_df")
        src = edit_once(SOURCE, line, line + "    _refhash_probe = 1\n")
        self.assertEqual(restaled(src), {"scf_df"})

    def test_shared_helper_restales_exactly_its_users(self):
        # converge_tight is called by gen_rks, gen_scf_mgga, gen_scf_robust, gen_full_grad,
        # gen_rimp2_uhf, gen_dh, gen_sph_corr, gen_vib_thermo (so all three
        # vib_thermo_* cases, which share that one generator), gen_opt_ts
        # (opt_ts_hcn), gen_rsh_g (the three rsh_g_* cases), gen_h_scf (the twelve h_* SCF cases), gen_soscf, gen_mom_excited, gen_chelpg, gen_dma, gen_dma_split, gen_esp_damping, gen_imagfreq (the three imagfreq_* cases), gen_scf_props, gen_ecp_scf,
        # gen_fukui_chelpg, gen_ecp_grad, gen_ccsd_grad, gen_ccsd_t_response, gen_ccsd_t_response_deg, gen_sym_scf_cs, gen_sym_c2, gen_sym_c2v, gen_sym_ci, gen_sym_subgroup, gen_sym_d2,
        # gen_sym_c2h, gen_sym_c2h_subgroup, gen_sym_d2h, gen_sym_d2h_subgroup, gen_sym_tops, gen_rccsd_ints, gen_uccsd_ints, and through
        # _gen_rimp2_one / _gen_scf_df_one / _gen_cphf_one / _gen_cpks_one / _gen_nmr_one /
        # _gen_tddft_one / _gen_tddft_grad_one / _gen_tddft_rpa_grad_one by gen_rimp2 / gen_scf_df / gen_cphf / gen_cphf_uhf / gen_cpks / gen_nmr / gen_tddft /
        # gen_rpa / gen_tddft_grad / gen_tddft_rpa_grad, and by gen_tddft_s1_min and gen_tddft_sph (the
        # six tddft_sph_* cases) and gen_tddft_df (the twelve tddft_df_* cases),
        # gen_tddft_triplet (the six tddft_triplet_* cases), gen_tddft_open (the eight tddft_open_* cases) and gen_spin_coupling (the five spin_coupling_* cases) directly. Update
        # this set when a new generator starts calling it.
        src = edit_once(SOURCE, "conv_tol_grad=1.0e-8, max_cycle=200,",
                        "conv_tol_grad=1.0e-8, max_cycle=201,")
        self.assertEqual(restaled(src),
                         {"rks", "scf_mgga", "scf_robust", "rimp2", "scf_df", "full_grad",
                          "rimp2_uhf", "dh", "sph_corr", "cphf", "cphf_uhf", "cpks", "nmr", "tddft", "tddft_grad", "tddft_s1_min", "tddft_rpa_grad", "rpa",
                          "vib_thermo_water", "vib_thermo_hcn", "vib_thermo_nh3_planar",
                          "opt_ts_hcn", "rsh_g_water_wb97x", "rsh_g_nh2_wb97x", "rsh_g_water_wb97xv",
                          "soscf", "mom_excited", "chelpg", "dma", "dma_split", "esp_damping", "imagfreq_water_exact", "imagfreq_formamide_exact", "imagfreq_formamide_df", "scf_props", "ecp_scf", "fukui_chelpg", "ecp_grad", "ccsd_grad", "ccsd_t_response", "ccsd_t_response_deg", "sym_scf_cs", "sym_c2",
                          "sym_c2v", "sym_ci", "sym_subgroup", "sym_d2", "sym_c2h", "sym_c2h_subgroup", "sym_d2h",
                          "sym_d2h_subgroup", "sym_tops", "rccsd_ints", "uccsd_ints",
                          "h_rhf_water_min", "h_rhf_water_min_cart", "h_uhf_hco_min", "h_lda_water_min",
                          "h_pbe_n2_min", "h_b3lyp_hco_min", "h_r2scan_water_min", "h_rhf_water_prims",
                          "h_rhf_n2_prims", "h_pbe_water_prims", "h_rhf_water_cc5z", "h_wb97x_water_min",
                          "tddft_sph_water_hf", "tddft_sph_water_pbe", "tddft_sph_water_b3lyp",
                          "tddft_sph_formamide_hf", "tddft_sph_formamide_pbe", "tddft_sph_formamide_b3lyp",
                          "tddft_df_water_cart_hf", "tddft_df_water_cart_pbe", "tddft_df_water_cart_b3lyp",
                          "tddft_df_water_sph_hf", "tddft_df_water_sph_pbe", "tddft_df_water_sph_b3lyp",
                          "tddft_df_formamide_cart_hf", "tddft_df_formamide_cart_pbe",
                          "tddft_df_formamide_cart_b3lyp", "tddft_df_formamide_sph_hf",
                          "tddft_df_formamide_sph_pbe", "tddft_df_formamide_sph_b3lyp",
                          "tddft_triplet_water_cart_hf", "tddft_triplet_water_cart_svwn",
                          "tddft_triplet_water_cart_pbe", "tddft_triplet_water_cart_b3lyp",
                          "tddft_triplet_formaldehyde_sph_hf", "tddft_triplet_formaldehyde_sph_b3lyp",
                          "tddft_open_nh2_631gs_hf", "tddft_open_nh2_631gs_svwn",
                          "tddft_open_nh2_631gs_pbe", "tddft_open_nh2_631gs_b3lyp",
                          "tddft_open_ch2_triplet_ccpvdz_hf", "tddft_open_ch2_triplet_ccpvdz_pbe",
                          "tddft_open_ch2_triplet_ccpvdz_bhhlyp", "tddft_open_ch2_triplet_daugccpvdz_b3lyp",
                          "spin_coupling_water_cart_hf", "spin_coupling_water_cart_svwn",
                          "spin_coupling_water_cart_pbe", "spin_coupling_formaldehyde_sph_hf",
                          "spin_coupling_formaldehyde_sph_b3lyp",
                          "field_deriv_h2o2_hf", "field_deriv_water_svwn", "field_deriv_h2o2_pbe",
                          "field_deriv_water_b3lyp", "ir_raman_water", "ir_raman_ethylene",
                          "hessian_rhf_water_6-31gs", "hessian_rhf_water_cc-pvdz",
                          "hessian_rhf_water_cc-pvtz", "hessian_rhf_water2_6-31gs",
                          "hessian_rimp2_water_6-31gs", "hessian_rimp2_water_cc-pvdz",
                          "hessian_rimp2_water_cc-pvtz",
                          "hessian_uhf_water_cation_6-31gs", "hessian_uhf_water_cation_cc-pvtz",
                          "hessian_uhf_water_triplet_cc-pvdz", "hessian_uhf_h2_cation_cc-pvdz",
                          "hessian_dh_b2plyp_6-31gs", "hessian_dh_mpw2plyp_cc-pvdz",
                          "hessian_dh_pbe_6-31gs",
                          "hessian_dft_water_svwn", "hessian_dft_water_pbe", "hessian_dft_water_b3lyp",
                          "hessian_dft_water_r2scan", "hessian_dft_water_m062x", "hessian_dft_water_wb97x-v",
                          "hessian_dft_water_wb97m-v", "hessian_dft_cation_svwn", "hessian_dft_cation_tpss",
                          "hessian_dft_cation_wb97x", "hessian_dft_triplet_pbe", "hessian_dft_h2p_tpss",
                          "hessian_dft_h3_wb97x-v", "hessian_dft_cation_m062x",
                          "hessian_df_6-31gs_hf", "hessian_df_cc-pvdz_hf", "hessian_df_6-31gs_pbe",
                          "hessian_df_cc-pvdz_pbe", "hessian_df_cc-pvdz_b3lyp", "hessian_df_6-31gs_r2scan",
                          "hessian_df_cc-pvdz_m062x",
                          "hessian_ecp_hi_def2-svp", "hessian_ecp_teh2_def2-svp", "hessian_ecp_hi_dimer_def2-svp",
                          "hessian_ecp_hi_cation_def2-svp", "hessian_ecp_hi_def2-tzvp"})

    def test_case_arguments_restale_only_that_case(self):
        src = edit_once(SOURCE, '"basis_sets/cc-pvdz.json", 1e-9),',
                        '"basis_sets/cc-pvdz.json", 1e-8),')
        self.assertEqual(restaled(src), {"rys_fock_water_ccpvdz"})

    def test_comments_docstrings_and_layout_restale_nothing(self):
        src = SOURCE
        # A comment on its own line and at the end of a code line.
        src = edit_once(src, "def converge_tight(", "# a new comment\ndef converge_tight(")
        line = body_line(src, "gen_scf_df")
        src = edit_once(src, line, line.rstrip("\n") + "  # trailing comment\n")
        # A docstring rewritten, and blank lines added between definitions.
        src = edit_once(src, '    """Refuse an mf whose own `converged` flag is unset.',
                        '    """Refuse an mf whose `converged` flag is unset (reworded).')
        src = edit_once(src, "\n\ndef gen_rks():", "\n\n\n\ndef gen_rks():")
        self.assertEqual(restaled(src), set())

    def test_header_names_the_generator_function(self):
        self.assertEqual(BASE.function("scf_df"), "gen_scf_df")
        self.assertEqual(BASE.function("rys_fock_water_ccpvdz"), "gen_rys_fock")

    def test_imports_hash_the_same_on_every_python(self):
        # 3.15 gave Import/ImportFrom an `is_lazy` field (PEP 810); a plain
        # import must serialise as it did before, or every generator with a
        # function-local import restales when CI's Python moves.
        tree = ast.parse("import numpy\nfrom pyscf import gto")
        self.assertEqual(refhash._canon(tree.body[0]),
                         "Import(names=[alias(name='numpy')])")
        self.assertEqual(refhash._canon(tree.body[1]),
                         "ImportFrom(module='pyscf',names=[alias(name='gto')],level=0)")


if __name__ == "__main__":
    unittest.main(verbosity=2)
