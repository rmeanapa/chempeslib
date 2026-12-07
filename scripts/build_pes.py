#!/usr/bin/env python3
"""Build discovered CHEMPOTPY f2py extensions with structured results."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import List, Optional, Sequence

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT))

from chempotpy.core.registry import SurfaceSource, discover_surface_sources


SUPPORT_SOURCES = {
    ("He4", "He4_4B_NA_GP_2023"): (
        "chempotpy_he4_classifier.f90",
        "chempotpy_he4_gp_parameters.f90",
    ),
    ("H6", "H6_paraH2_3B_RKHS_2022"): (
        "chempotpy_h6_parah2_parameters.f90",
    ),
    ("H8", "H8_paraH2_4B_NN_2024"): (
        "chempotpy_h8_parah2_parameters.f90",
    ),
    ("HDCO_H2", "HDCO_H2_VLM_2026"): (
        "chempotpy_hdco_h2_parameters.f90",
    ),
    ("D2CO_H2", "D2CO_H2_VLM_2026"): (
        "chempotpy_d2co_h2_parameters.f90",
    ),
    ("H2BN", "H2BN_Ortho_PIPNN_2025"): (
        "chempotpy_h2bn_ortho_parameters.f90",
        "chempotpy_h2bn_ortho_runtime.f90",
    ),
    ("nAlkane", "nAlkane_MB_PIP_2024"): (
        "chempotpy_nalkane_bemsa2.f90",
        "chempotpy_nalkane_bemsa3.f90",
        "chempotpy_nalkane_bemsa21.f90",
        "chempotpy_nalkane_bemsa4.f90",
        "chempotpy_nalkane_bemsa31.f90",
        "chempotpy_nalkane_bemsa22.f90",
        "chempotpy_nalkane_parameters.f90",
        "chempotpy_nalkane_runtime.f90",
    ),
    ("nAlkane", "chempotpy_nalkane_runtime"): (
        "chempotpy_nalkane_bemsa2.f90",
        "chempotpy_nalkane_bemsa3.f90",
        "chempotpy_nalkane_bemsa21.f90",
        "chempotpy_nalkane_bemsa4.f90",
        "chempotpy_nalkane_bemsa31.f90",
        "chempotpy_nalkane_bemsa22.f90",
        "chempotpy_nalkane_parameters.f90",
    ),
    ("NOH2p", "NOH2p_4D_RKHS_2020"): (
        "chempotpy_noh2p_4d_rkhs_parameters.f90",
    ),
    ("SO2", "SO2_X_CCSDTF12_2016"): (
        "chempotpy_so2_spline_runtime.f90",
        "chempotpy_so2_x_ccsdtf12_parameters.f90",
    ),
    ("SO2", "SO2_X_MRCIF12_2016"): (
        "chempotpy_so2_spline_runtime.f90",
        "chempotpy_so2_x_mrcif12_parameters.f90",
    ),
    ("SO2", "SO2_C_MRCIF12_2016"): (
        "chempotpy_so2_spline_runtime.f90",
        "chempotpy_so2_c_mrcif12_parameters.f90",
    ),
    ("C2OHe", "C2OHe_RANGE_2025"): (
        "chempotpy_c2ohe_range_parameters.f90",
    ),
    ("Rb2", "Rb2_3Su_RPRKHS_2021"): (
        "chempotpy_rb2_rprkhs_parameters.f90",
    ),
    ("Rb3", "Rb3_4A2p_RPRKHS_2021"): (
        "chempotpy_rb3_rprkhs_parameters.f90",
    ),
    **{
        ("C6H6O", surface): (
            "chempotpy_phenol_lan_2005.f90",
        )
        for surface in (
            "C6H6O_Phenol_Lan_2005",
            "C6H6O_Phenol_Lan_2005_DPEM",
        )
    },
    ("H2_H2O20", "H2_H2O20_SPCE_2005"): (
        "chempotpy_h2_h2o20_parameters.f90",
    ),
    ("C4H4N2O2", "C4H4N2O2_Uracil_VCM_2015_DPEM"): (
        "chempotpy_uracil_vcm_parameters.f90",
    ),
    ("HNO2", "HNO2_Richter_2004"): (
        "chempotpy_hono_polynomial.f90",
    ),
    ("NO3", "NO3_2Epp_Viel_2017_DPEM"): (
        "chempotpy_no3_jcp2017_kernel.f90",
    ),
    **{
        ("ClH2p", surface): (
            "chempotpy_clh2p_botschwina_support.f90",
        )
        for surface in (
            "ClH2p_Botschwina_CEPA1_1988",
            "ClH2p_Botschwina_CEPA1_Corrected_1988",
        )
    },
    ("ClH2p", "ClH2p_CCSDT_F12_2023"): (
        "chempotpy_clh2p_ccsdt_f12_parameters.f90",
    ),
    ("H2SiN", "H2SiN_RCCSDT_F12a_2011"): (
        "chempotpy_h2sin_f12a_parameters.f90",
    ),
    ("H2NSi", "H2NSi_RCCSDT_F12a_2011"): (
        "chempotpy_h2nsi_f12a_parameters.f90",
    ),
    ("HNNHp", "HNNHp_CC5_2009"): (
        "chempotpy_hnnhp_cc5_parameters.f90",
    ),
    **{
        ("C3", surface): (
            "chempotpy_c3_rocha_dmbe_support.f90",
        )
        for surface in (
            "C3_1Ap_DMBEII_2018",
            "C3_1Ap_DMBE_ES_SS_BETA10_2018",
            "C3_1Ap_DMBE_ES_SS_BETA50_2018",
        )
    },
    **{
        ("C3", surface): (
            "chempotpy_c3_rocha_chipr_support.f90",
        )
        for surface in (
            "C3_3Ap_CHIPR_2019",
            "C3_3Ap_CHIPR_2BD_EXP_2019",
        )
    },
    ("SiC2", "SiC2_1Ap_CHIPR_2022"): (
        "chempotpy_sic2_rocha_chipr_support.f90",
    ),
    ("C4", "C4_3Ag_DMBE_2018"): (
        "chempotpy_c4_rocha_dmbe_support.f90",
    ),
    ("C3H", "C3H_2Ap_CHIPR_2019"): (
        "chempotpy_c3h_rocha_chipr_support.f90",
    ),
    ("CH2p", "CH2p_3x3_DPEM_2025"): (
        "chempotpy_ch2p_long_range.f90",
    ),
    ("NeNO", "NeNO_Klos_2016_v0"): (
        "chempotpy_neno_parameters.f90",
        "chempotpy_neno_runtime.f90",
    ),
    ("NeNO", "NeNO_Klos_2016_v2"): (
        "chempotpy_neno_parameters.f90",
        "chempotpy_neno_runtime.f90",
    ),
    ("NeNO", "chempotpy_neno_runtime"): (
        "chempotpy_neno_parameters.f90",
    ),
    ("H3FO", "H3FO_Tew_2022"): (
        "chempotpy_h3fo_tew_parameters.f90",
    ),
    ("H3O2m", "H3O2m_sGDML_2024"): (
        "chempotpy_h3o2m_sgdml_parameters.f90",
    ),
    ("H2Sp", "H2Sp_2QApp_NN_2025_DPEM"): (
        "chempotpy_h2sp_2qapp_nn_2025_parameters.f90",
    ),
    ("H4", "H4_PIPNN_2024"): (
        "chempotpy_h4_pipnn_2024_parameters.f90",
    ),
    ("NaH2", "NaH2_NN_2024"): (
        "chempotpy_nah2_nn_2024_parameters.f90",
    ),
    ("SiOH", "HOSi_MBE_2024"): (
        "chempotpy_hosi_mbe_2024_parameters.f90",
    ),
    ("CH4Ni", "CH4Ni_EAM6_J1_1996"): (
        "chempotpy_ch4ni_ni111_parameters.f90",
        "chempotpy_ch4ni_runtime.f90",
    ),
    ("CH4Ni", "chempotpy_ch4ni_runtime"): (
        "chempotpy_ch4ni_ni111_parameters.f90",
    ),
    ("HNi", "HNi_EAM5_1995"): (
        "chempotpy_hni_ni111_parameters.f90",
        "chempotpy_hni_eam5_parameters.f90",
    ),
    ("HNi", "HNi_EAM6_1996"): (
        "chempotpy_hni_ni111_parameters.f90",
        "chempotpy_hni_eam67_parameters.f90",
        "chempotpy_hni_eam67_runtime.f90",
    ),
    ("HNi", "HNi_EAM7_1998"): (
        "chempotpy_hni_ni111_parameters.f90",
        "chempotpy_hni_eam67_parameters.f90",
        "chempotpy_hni_eam67_runtime.f90",
    ),
    ("HNi", "chempotpy_hni_eam67_runtime"): (
        "chempotpy_hni_eam67_parameters.f90",
    ),
    ("malonaldehyde", "malonaldehyde_MHT_2014"): (
        "chempotpy_malonaldehyde_mht_parameters.f90",
    ),
    ("C2H4O4", "C2H4O4_FAD_PIP"): (
        "chempotpy_c2h4o4_parameters.f90",
        "chempotpy_c2h4o4_invariants.f90",
    ),
    **{
        ("CO2", surface): (
            "chempotpy_co2_{}_parameters.f90".format(key),
            "chempotpy_co2_asymptotic_parameters.f90",
            "chempotpy_co2_rkhs_runtime.f90",
        )
        for surface, key in (
            ("CO2_1Ap_RKHS", "1ap"),
            ("CO2_1App_RKHS", "1app"),
            ("CO2_21Ap_RKHS", "21ap"),
            ("CO2_3Ap_RKHS", "3ap"),
            ("CO2_3App_RKHS", "3app"),
        )
    },
    ("CO2", "chempotpy_co2_rkhs_runtime"): (
        "chempotpy_co2_asymptotic_parameters.f90",
    ),
    ("CO2CO", "CO2CO_FINN_2025"): (
        "chempotpy_co2co_finn_2025_parameters.f90",
    ),
    ("OH3", "OH3_CXZ_2013"): (
        "chempotpy_oh3_cxz_2013_parameters.f90",
    ),
    ("CH2OH", "CH2OH_Surfgen_2state_2018"): (
        "chempotpy_ch2oh_surfgen_basis.f90",
        "chempotpy_ch2oh_2state_parameters.f90",
        "chempotpy_ch2oh_surfgen_runtime.f90",
    ),
    ("CH2OH", "CH2OH_Surfgen_2state_2018_DPEM"): (
        "chempotpy_ch2oh_surfgen_basis.f90",
        "chempotpy_ch2oh_2state_parameters.f90",
        "chempotpy_ch2oh_surfgen_runtime.f90",
    ),
    ("CH2OH", "CH2OH_Surfgen_3state_2017"): (
        "chempotpy_ch2oh_surfgen_basis.f90",
        "chempotpy_ch2oh_3state_parameters.f90",
        "chempotpy_ch2oh_surfgen_runtime.f90",
    ),
    ("CH2OH", "CH2OH_Surfgen_3state_2017_DPEM"): (
        "chempotpy_ch2oh_surfgen_basis.f90",
        "chempotpy_ch2oh_3state_parameters.f90",
        "chempotpy_ch2oh_surfgen_runtime.f90",
    ),
    ("CH2OH", "chempotpy_ch2oh_surfgen_runtime"): (
        "chempotpy_ch2oh_surfgen_basis.f90",
    ),
    ("NH3", "NH3_Surfgen_2state_2012"): (
        "chempotpy_nh3_surfgen_parameters.f90",
        "chempotpy_nh3_surfgen_runtime.f90",
    ),
    ("NH3", "NH3_Surfgen_2state_2012_DPEM"): (
        "chempotpy_nh3_surfgen_parameters.f90",
        "chempotpy_nh3_surfgen_runtime.f90",
    ),
    ("NH3", "chempotpy_nh3_surfgen_runtime"): (
        "chempotpy_nh3_surfgen_parameters.f90",
    ),
    ("C2H2N2O", "C2H2N2O_PIPNN"): (
        "chempotpy_c2h2n2o_pipnn_parameters.f90",
    ),
    ("C2H2O", "C2H2O_PIPNN"): (
        "chempotpy_c2h2o_pipnn_parameters.f90",
    ),
    ("CH3CN", "CH3CN_CC_PIPNN_2025"): (
        "chempotpy_ch3cn_cc_pipnn_2025_parameters.f90",
        "chempotpy_ch3cn_cc_pipnn_2025_basis.f90",
    ),
    ("H4O", "H4O_CC_MRCI_PIPNN_2022"): (
        "chempotpy_h4o_cc_mrci_pipnn_2022_parameters.f90",
        "chempotpy_h4o_cc_mrci_pipnn_2022_basis.f90",
    ),
    ("H4S2", "H4S2_CC_PIPNN_2024"): (
        "chempotpy_h4s2_cc_pipnn_2024_parameters.f90",
        "chempotpy_h4s2_cc_pipnn_2024_basis.f90",
    ),
    ("CH5O", "CH5O_CC_PIPNN_2020"): (
        "chempotpy_ch5o_cc_pipnn_2020_parameters.f90",
        "chempotpy_ch5o_cc_pipnn_2020_basis.f90",
    ),
    ("NH4m", "NH4m_CC_PIPNN_2022"): (
        "chempotpy_nh4m_cc_pipnn_2022_parameters.f90",
        "chempotpy_nh4m_cc_pipnn_2022_basis.f90",
    ),
    ("ClH4N", "NH3_HCl_FI_NN_2026"): (
        "chempotpy_nh3_hcl_fi_nn_parameters.f90",
        "chempotpy_nh3_hcl_fi_basis.f90",
    ),
    ("ClH6NO", "NH3_HCl_H2O_FI_NN_2026"): (
        "chempotpy_nh3_hcl_h2o_fi_nn_parameters.f90",
        "chempotpy_nh3_hcl_h2o_fi_basis.f90",
    ),
    ("ArNO", "ArNO_Ap_PIPNN"): (
        "chempotpy_arno_spline_parameters.f90",
    ),
    ("ArNO", "ArNO_App_PIPNN"): (
        "chempotpy_arno_spline_parameters.f90",
    ),
    ("H3", "H3_GEN_A2_2002"): ("chempotpy_h3_2002_basis.f90",),
    ("H3", "H3_GEN_A3_2002"): ("chempotpy_h3_2002_basis.f90",),
    ("H3", "H3_GEN_A4_2002"): ("chempotpy_h3_2002_basis.f90",),
    ("H3", "H3_GEN_CCI_2002"): ("chempotpy_h3_2002_basis.f90",),
    ("H2CO", "H2CO_PIP"): (
        "chempotpy_h2co_pip_parameters.f90",
    ),
    ("CH4", "CH4_GEN_SP_2001"): (
        "chempotpy_ch4_t8_parameters.f90",
        "ch4_t8.f90",
    ),
    ("CH4", "CH4_MRCI_PIPNN_2015"): (
        "chempotpy_ch4_mrci_pipnn_2015_parameters.f90",
        "chempotpy_ch4_mrci_pipnn_2015_basis.f90",
    ),
    ("CH4", "ch4_t8"): (
        "chempotpy_ch4_t8_parameters.f90",
    ),
    ("CH2O", "CH2O_PIPNN"): (
        "chempotpy_ch2o_pipnn_parameters.f90",
    ),
    ("CH2O2", "CH2O2_PIPNN"): (
        "chempotpy_ch2o2_pipnn_parameters.f90",
    ),
    ("CH2O2", "CH2O2_LOCAL_PIPNN"): (
        "chempotpy_ch2o2_local_pipnn_parameters.f90",
    ),
    ("CH4OCl", "CH4OCl_PIPNN"): (
        "chempotpy_ch4ocl_pipnn_parameters.f90",
    ),
    ("CH4OF", "CH4OF_PIPNN"): (
        "chempotpy_ch4of_pipnn_parameters.f90",
    ),
    ("H4SiCl", "H4SiCl_CC_PIPNN_2022"): (
        "chempotpy_h4sicl_cc_pipnn_2022_parameters.f90",
        "chempotpy_h4sicl_cc_pipnn_2022_basis.f90",
    ),
    ("C2N", "C2N_PIPNN_Ap"): (
        "chempotpy_c2n_pipnn_ap_parameters.f90",
    ),
    ("C2N", "C2N_PIPNN_App"): (
        "chempotpy_c2n_pipnn_app_parameters.f90",
    ),
    ("ClH2O", "ClH2O_PIPNN"): (
        "chempotpy_clh2o_pipnn_parameters.f90",
    ),
    ("C3H7NO", "C3H7NO_PIP"): ("chempotpy_c3h7no_pip_parameters.f90",),
    ("COCO", "COCO_PIPNN"): ("chempotpy_coco_pipnn_parameters.f90",),
    ("FH2O", "FH2O_PIPNN"): ("chempotpy_fh2o_pipnn_parameters.f90",),
    ("FH2O", "FH2O_SOC_PIPNN"): (
        "chempotpy_fh2o_pipnn_parameters.f90",
    ),
    ("F2H2", "F2H2_GEN_JBKKL_1990"): (
        "chempotpy_f2h2_jbkkl_parameters.f90",
    ),
    ("N4", "N4_1A_PIPNN"): ("chempotpy_n4_pipnn_parameters.f90",),
    ("N4", "N4_BDTC_2014"): ("chempotpy_n4_bdtc_parameters.f90",),
    ("N3", "N3_4App_RKHS_2024"): (
        "chempotpy_n3_4app_rkhs_1_parameters.f90",
        "chempotpy_n3_4app_rkhs_2_parameters.f90",
        "chempotpy_n3_4app_rkhs_3_parameters.f90",
        "chempotpy_n3_4app_rkhs_runtime.f90",
    ),
    ("N3", "chempotpy_n3_4app_rkhs_runtime"): (
        "chempotpy_n3_4app_rkhs_1_parameters.f90",
        "chempotpy_n3_4app_rkhs_2_parameters.f90",
        "chempotpy_n3_4app_rkhs_3_parameters.f90",
    ),
    **{
        ("N2O", surface): (
            "chempotpy_n2o_3ap_n2_parameters.f90",
            "chempotpy_n2o_3ap_no_parameters.f90",
            "chempotpy_n2o_3app_n2_parameters.f90",
            "chempotpy_n2o_3app_no_parameters.f90",
            "chempotpy_n2o_rkhs_runtime.f90",
        )
        for surface in ("N2O_3Ap_RKHS_2020", "N2O_3App_RKHS_2020")
    },
    ("N2O", "chempotpy_n2o_rkhs_runtime"): (
        "chempotpy_n2o_3ap_n2_parameters.f90",
        "chempotpy_n2o_3ap_no_parameters.f90",
        "chempotpy_n2o_3app_n2_parameters.f90",
        "chempotpy_n2o_3app_no_parameters.f90",
    ),
    **{
        ("NO2", surface): (
            "chempotpy_no2_2ap_o2_parameters.f90",
            "chempotpy_no2_2ap_no_parameters.f90",
            "chempotpy_no2_4ap_o2_parameters.f90",
            "chempotpy_no2_4ap_no_parameters.f90",
            "chempotpy_no2_2app_o2_parameters.f90",
            "chempotpy_no2_2app_no_parameters.f90",
            "chempotpy_no2_rkhs_runtime.f90",
        )
        for surface in (
            "NO2_2Ap_RKHS_2020",
            "NO2_4Ap_RKHS_2020",
            "NO2_2App_RKHS_2020",
        )
    },
    ("NO2", "chempotpy_no2_rkhs_runtime"): (
        "chempotpy_no2_2ap_o2_parameters.f90",
        "chempotpy_no2_2ap_no_parameters.f90",
        "chempotpy_no2_4ap_o2_parameters.f90",
        "chempotpy_no2_4ap_no_parameters.f90",
        "chempotpy_no2_2app_o2_parameters.f90",
        "chempotpy_no2_2app_no_parameters.f90",
    ),
    **{
        ("CNO", surface): (
            "chempotpy_cno_2ap_cn_parameters.f90",
            "chempotpy_cno_2ap_no_parameters.f90",
            "chempotpy_cno_2ap_co_parameters.f90",
            "chempotpy_cno_2app_cn_parameters.f90",
            "chempotpy_cno_2app_no_parameters.f90",
            "chempotpy_cno_2app_co_parameters.f90",
            "chempotpy_cno_4app_cn_parameters.f90",
            "chempotpy_cno_4app_no_parameters.f90",
            "chempotpy_cno_4app_co_parameters.f90",
            "chempotpy_cno_rkhs_runtime.f90",
        )
        for surface in (
            "CNO_2Ap_RKHS_2018",
            "CNO_2App_RKHS_2018",
            "CNO_4App_RKHS_2018",
        )
    },
    ("CNO", "chempotpy_cno_rkhs_runtime"): (
        "chempotpy_cno_2ap_cn_parameters.f90",
        "chempotpy_cno_2ap_no_parameters.f90",
        "chempotpy_cno_2ap_co_parameters.f90",
        "chempotpy_cno_2app_cn_parameters.f90",
        "chempotpy_cno_2app_no_parameters.f90",
        "chempotpy_cno_2app_co_parameters.f90",
        "chempotpy_cno_4app_cn_parameters.f90",
        "chempotpy_cno_4app_no_parameters.f90",
        "chempotpy_cno_4app_co_parameters.f90",
    ),
    **{
        ("HeH2p", surface): (
            "chempotpy_heh2p_fci_rkhs_parameters.f90",
            "chempotpy_heh2p_mrciq_lr_rkhs_parameters.f90",
            "chempotpy_heh2p_mp2_rkhs_parameters.f90",
            "chempotpy_heh2p_rkhs_runtime.f90",
        )
        for surface in (
            "HeH2p_FCI_RKHS_2019",
            "HeH2p_MRCIQ_LR_RKHS_2019",
            "HeH2p_MP2_RKHS_2023",
        )
    },
    ("HeH2p", "chempotpy_heh2p_rkhs_runtime"): (
        "chempotpy_heh2p_fci_rkhs_parameters.f90",
        "chempotpy_heh2p_mrciq_lr_rkhs_parameters.f90",
        "chempotpy_heh2p_mp2_rkhs_parameters.f90",
    ),
    ("NeH2p", "NeH2p_CCSDT_RKHS_2023"): (
        "chempotpy_neh2p_ccsdt_rkhs_parameters.f90",
        "chempotpy_neh2p_rkhs_runtime.f90",
    ),
    ("NeH2p", "chempotpy_neh2p_rkhs_runtime"): (
        "chempotpy_neh2p_ccsdt_rkhs_parameters.f90",
    ),
    ("N3p", "N3p_CCSDT_F12b_aVQZ_2020"): (
        "chempotpy_n3p_ccsdt_f12b_avqz_parameters.f90",
        "chempotpy_n3p_rkhs_runtime.f90",
    ),
    ("N3p", "N3p_CCSDT_F12b_aVTZ_2020"): (
        "chempotpy_n3p_ccsdt_f12b_avtz_parameters.f90",
        "chempotpy_n3p_rkhs_runtime.f90",
    ),
    ("N3p", "N3p_MRCISD_F12_aVTZ_2020"): (
        "chempotpy_n3p_mrcisd_f12_avtz_parameters.f90",
        "chempotpy_n3p_rkhs_runtime.f90",
    ),
    ("N3p", "N3p_MRCISD_aVTZ_2020"): (
        "chempotpy_n3p_mrcisd_avtz_parameters.f90",
        "chempotpy_n3p_rkhs_runtime.f90",
    ),
    ("HOBr", "HOBr_3App_PIP"): ("chempotpy_hobr_3app_parameters.f90",),
    ("H3ClO", "H3ClO_PIPNN"): (
        "chempotpy_h3clo_pipnn_parameters.f90",
    ),
    ("H3ClO", "H3ClO_PIP_2013"): (
        "chempotpy_hcl_h2o_pip_parameters.f90",
        "chempotpy_hcl_h2o_pip_basis.f90",
    ),
    ("H3Cl", "H3Cl_PIPNN"): (
        "chempotpy_h3cl_pipnn_parameters.f90",
    ),
    ("H3S", "H3S_PIPNN"): (
        "chempotpy_h3s_pipnn_parameters.f90",
    ),
    ("H4O2", "H4O2_PIP"): (
        "chempotpy_h4o2_pip_parameters.f90",
    ),
    ("H5O2p", "H5O2p_PIP_2005"): (
        "chempotpy_h5o2p_pip_parameters.f90",
        "chempotpy_h5o2p_pip_basis.f90",
    ),
    ("H7p", "H7p_PIP"): (
        "chempotpy_h7p_pip_parameters.f90",
        "chempotpy_h7p_pip_basis.f90",
    ),
    ("HClOH", "HClOH_PIPNN"): (
        "chempotpy_hcloh_pipnn_parameters.f90",
    ),
    ("HO3", "HO3_PIPNN"): (
        "chempotpy_ho3_pipnn_parameters.f90",
    ),
    ("K2Rb2", "K2Rb2_PIPNN"): (
        "chempotpy_k2rb2_pipnn_parameters.f90",
    ),
    ("N2HOCp", "N2HOCp_PIPNN"): (
        "chempotpy_n2hocp_pipnn_parameters.f90",
    ),
    ("NO2", "NO2_2Ap_PIPNN"): (
        "chempotpy_no2_2ap_pipnn_parameters.f90",
    ),
    ("NO2", "NO2_4Ap_PIPNN"): (
        "chempotpy_no2_4ap_pipnn_parameters.f90",
    ),
    ("NO2", "NO2_6Ap_PIPNN"): (
        "chempotpy_no2_6ap_pipnn_parameters.f90",
    ),
    ("O2H3", "O2H3_PIPNN"): (
        "chempotpy_o2h3_pipnn_parameters.f90",
    ),
    ("NaH2p", "NaH2p_3D_RKHS_2008"): (
        "chempotpy_nah2p_3d_2008_parameters.f90",
    ),
    ("AgAuHm", "AgAuHm_NN_2024"): (
        "chempotpy_agauhm_nn_parameters.f90",
    ),
    ("N2O", "N2O_Ames1_2023"): (
        "chempotpy_n2o_ames1_parameters.f90",
    ),
    ("N2O", "N2O_1Ap_RKHS_2020"): (
        "chempotpy_n2o_1ap_rkhs_2020_parameters.f90",
    ),
    ("N2O", "N2O_Ames_B1b_2025"): (
        "chempotpy_n2o_ames_b1b_2025_parameters.f90",
        "chempotpy_n2o_refined_runtime.f90",
    ),
    ("N2O", "N2O_D2n_2026"): (
        "chempotpy_n2o_d2n_2026_parameters.f90",
        "chempotpy_n2o_refined_runtime.f90",
    ),
    ("N2O", "N2O_D2nB_2026"): (
        "chempotpy_n2o_d2nb_2026_parameters.f90",
        "chempotpy_n2o_refined_runtime.f90",
    ),
    ("CS2", "CS2_Ames1_2024"): (
        "chempotpy_cs2_ames1_parameters.f90",
    ),
    ("OCS", "OCS_Ames1_2025"): (
        "chempotpy_ocs_ames1_parameters.f90",
    ),
    ("HeCO2", "HeCO2_MB_PIP_2026"): (
        "chempotpy_heco2_mb_pip_2026_parameters.f90",
    ),
    ("O3", "O3_1Ap_RKHS"): (
        "chempotpy_o3_1ap_rkhs_parameters.f90",
    ),
    ("CH2O", "CH2O_RKHS"): (
        "chempotpy_ch2o_rkhs_parameters.f90",
    ),
}
CORE_FORTRAN_ROOT = REPOSITORY_ROOT / "chempotpy" / "core"
CORE_MODULE_SOURCES = {
    "chempotpy_ames_spectroscopic": (
        CORE_FORTRAN_ROOT / "chempotpy_ames_spectroscopic.f90"
    ),
    "chempotpy_atomic_elements": (
        CORE_FORTRAN_ROOT / "chempotpy_atomic_elements.f90"
    ),
    "chempotpy_contract": CORE_FORTRAN_ROOT / "chempotpy_contract.f90",
    "chempotpy_dispersion": CORE_FORTRAN_ROOT / "chempotpy_dispersion.f90",
    "chempotpy_blas": CORE_FORTRAN_ROOT / "chempotpy_blas.f90",
    "chempotpy_finite_difference": (
        CORE_FORTRAN_ROOT / "chempotpy_finite_difference.f90"
    ),
    "chempotpy_geometry": CORE_FORTRAN_ROOT / "chempotpy_geometry.f90",
    "chempotpy_internal_coordinates": (
        CORE_FORTRAN_ROOT / "chempotpy_internal_coordinates.f90"
    ),
    "chempotpy_interpolation": (
        CORE_FORTRAN_ROOT / "chempotpy_interpolation.f90"
    ),
    "chempotpy_kinds": CORE_FORTRAN_ROOT / "chempotpy_kinds.f90",
    "chempotpy_legacy_coordinates": (
        CORE_FORTRAN_ROOT / "chempotpy_legacy_coordinates.f90"
    ),
    "chempotpy_legacy_units": (
        CORE_FORTRAN_ROOT / "chempotpy_legacy_units.f90"
    ),
    "chempotpy_constants": (
        CORE_FORTRAN_ROOT / "chempotpy_constants.f90"
    ),
    "chempotpy_status": CORE_FORTRAN_ROOT / "chempotpy_status.f90",
    "chempotpy_provider_registry": (
        CORE_FORTRAN_ROOT / "chempotpy_provider_registry.f90"
    ),
    "chempotpy_socket_server": (
        CORE_FORTRAN_ROOT / "chempotpy_socket_server.f90"
    ),
    "chempotpy_socket_wire": (
        CORE_FORTRAN_ROOT / "chempotpy_socket_wire.f90"
    ),
    "chempotpy_surfgen": CORE_FORTRAN_ROOT / "chempotpy_surfgen.f90",
    "chempotpy_linear_algebra": (
        CORE_FORTRAN_ROOT / "chempotpy_linear_algebra.f90"
    ),
    "chempotpy_neural_network": (
        CORE_FORTRAN_ROOT / "chempotpy_neural_network.f90"
    ),
    "chempotpy_polynomials": CORE_FORTRAN_ROOT / "chempotpy_polynomials.f90",
    "chempotpy_quadrature": CORE_FORTRAN_ROOT / "chempotpy_quadrature.f90",
    "chempotpy_rkhs": CORE_FORTRAN_ROOT / "chempotpy_rkhs.f90",
    "chempotpy_rigid_rotor_expansion": (
        CORE_FORTRAN_ROOT / "chempotpy_rigid_rotor_expansion.f90"
    ),
    "chempotpy_sgdml": CORE_FORTRAN_ROOT / "chempotpy_sgdml.f90",
    "chempotpy_special_functions": (
        CORE_FORTRAN_ROOT / "chempotpy_special_functions.f90"
    ),
    "chempotpy_units": CORE_FORTRAN_ROOT / "chempotpy_units.f90",
}
INTERNAL_DSYEV = (
    CORE_FORTRAN_ROOT / "chempotpy_dsyev.f90"
)
CORE_MODULE_COMPANIONS = {
    "chempotpy_linear_algebra": (INTERNAL_DSYEV,),
}
USE_PATTERN = re.compile(
    r"^\s*use(?:\s*,[^:]*)?\s*(?:::\s*)?([a-z][a-z0-9_]*)",
    flags=re.IGNORECASE | re.MULTILINE,
)
ENTRY_POINT_SOURCE_PATTERN = r"""
    ^[ \t]*(?:recursive[ \t]+)?subroutine[ \t]+{entry_point}[ \t]*\(.*?
    ^[ \t]*end[ \t]+subroutine(?:[ \t]+{entry_point})?[ \t]*$
"""
F2PY_KIND_MAP = {
    "real": {
        "real32": "float",
        "real64": "double",
        "wp": "double",
    }
}


def copy_ascii_source(source: Path, destination: Path) -> None:
    """Copy Fortran source while neutralizing non-ASCII comment bytes.

    NumPy's legacy f2py parser assumes ASCII unless an optional character-set
    detector is installed. Replacing each non-ASCII byte with one space keeps
    fixed-form columns stable and removes that optional build dependency.
    """

    content = source.read_bytes()
    destination.write_bytes(bytes(byte if byte < 128 else 32 for byte in content))


def write_f2py_kind_map(build_directory: Path) -> Path:
    """Write the explicit modern-Fortran-to-C kind mapping used by f2py."""

    mapping_path = build_directory / ".f2py_f2cmap"
    mapping_path.write_text(repr(F2PY_KIND_MAP) + "\n")
    return mapping_path


def extract_entry_point_source(
    source_text: str, entry_point: str
) -> str:
    """Return only the external Python-facing PES adapter procedure."""

    pattern = re.compile(
        ENTRY_POINT_SOURCE_PATTERN.format(
            entry_point=re.escape(entry_point)
        ),
        flags=re.IGNORECASE | re.MULTILINE | re.DOTALL | re.VERBOSE,
    )
    matches = tuple(pattern.finditer(source_text))
    if not matches:
        raise ValueError(
            "could not isolate external {} adapter".format(entry_point)
        )
    return matches[-1].group(0).rstrip() + "\n"


def generate_f2py_signature(
    source: SurfaceSource,
    build_directory: Path,
    python: str,
    environment: dict,
) -> tuple[Path, List[str], subprocess.CompletedProcess]:
    """Generate a signature that exposes only the historical PES adapter."""

    if source.entry_point is None:
        raise ValueError("a callable surface must have an entry point")
    adapter_path = build_directory / (
        source.surface_name + "_f2py_interface.f90"
    )
    adapter_path.write_text(extract_entry_point_source(
        source.path.read_text(errors="replace"), source.entry_point
    ))
    signature_path = build_directory / (source.surface_name + ".pyf")
    command = [
        python,
        "-m",
        "numpy.f2py",
        "-m",
        source.surface_name,
        "-h",
        str(signature_path),
        str(adapter_path),
        "only:",
        source.entry_point,
        ":",
    ]
    process = subprocess.run(
        command,
        cwd=build_directory,
        capture_output=True,
        text=True,
        env=environment,
    )
    return signature_path, command, process


@dataclass(frozen=True)
class BuildResult:
    """Store one extension build outcome and its diagnostic log path."""

    system_name: str
    surface_name: str
    source_path: str
    entry_point: str
    passed: bool
    skipped: bool
    artifact_path: Optional[str]
    log_path: str
    command: List[str]
    duration_seconds: float


def select_surfaces(
    system_name: Optional[str], surface_name: Optional[str]
) -> Sequence[SurfaceSource]:
    """Return callable surfaces in deterministic build order."""

    return tuple(
        source
        for source in discover_surface_sources()
        if source.is_surface
        and (system_name is None or source.system_name == system_name)
        and (surface_name is None or source.surface_name == surface_name)
    )


def core_fortran_dependencies(
    source_text: str,
    additional_sources: Sequence[Path] = (),
) -> Sequence[Path]:
    """Return bundled modules required by primary and support sources."""

    ordered = []
    resolved = set()
    resolving = set()

    def resolve(module_name: str) -> None:
        normalized_name = module_name.lower()
        source_path = CORE_MODULE_SOURCES.get(normalized_name)
        if source_path is None or normalized_name in resolved:
            return
        if normalized_name in resolving:
            raise ValueError(
                "circular bundled Fortran module dependency: {}".format(
                    normalized_name
                )
            )
        resolving.add(normalized_name)
        dependency_text = source_path.read_text(errors="replace")
        for dependency in USE_PATTERN.findall(dependency_text):
            resolve(dependency)
        resolving.remove(normalized_name)
        resolved.add(normalized_name)
        ordered.append(source_path)
        for companion in CORE_MODULE_COMPANIONS.get(normalized_name, ()):
            if companion not in ordered:
                ordered.append(companion)

    combined_text = source_text+"".join(
        "\n"+path.read_text(errors="replace")
        for path in additional_sources
    )
    for referenced_module in USE_PATTERN.findall(combined_text):
        resolve(referenced_module)
    return tuple(ordered)


def f2py_command(
    source: SurfaceSource,
    local_sources: Sequence[Path],
    python: str,
    backend: str,
    debug: bool = False,
) -> List[str]:
    """Return the f2py command for one normalized source set."""

    compiler_flags = "-fallow-argument-mismatch -std=legacy -O0"
    if debug:
        compiler_flags += " -g -fcheck=all -fbacktrace"
    command = [
        python,
        "-m",
        "numpy.f2py",
        "-c",
        "--backend",
        backend,
        "-m",
        source.surface_name,
        "--f77flags={}".format(compiler_flags),
        "--f90flags={}".format(compiler_flags),
    ]
    if debug:
        command.append("--debug")
    command.extend(str(path) for path in local_sources)
    if not any(path.suffix == ".pyf" for path in local_sources):
        command.extend(["only:", source.entry_point or "", ":"])
    return command


def normalized_sources(
    source: SurfaceSource, build_directory: Path
) -> Sequence[Path]:
    """Copy sources with suffixes matching their actual Fortran form."""

    suffix = ".f" if source.source_form == "fixed" else ".f90"
    local_source = build_directory / (source.surface_name + suffix)
    copy_ascii_source(source.path, local_source)
    signature_source = source.path.with_suffix(".pyf")
    source_text = source.path.read_text(errors="replace")
    local_sources = []
    if signature_source.exists():
        local_signature = build_directory / signature_source.name
        copy_ascii_source(signature_source, local_signature)
        local_sources.append(local_signature)
    support_sources = tuple(
        source.path.parent / support_name
        for support_name in SUPPORT_SOURCES.get(
            (source.system_name, source.surface_name), ()
        )
    )
    for core_source in core_fortran_dependencies(
        source_text, support_sources
    ):
        local_core = build_directory / core_source.name
        copy_ascii_source(core_source, local_core)
        local_sources.append(local_core)
    for support_source in support_sources:
        local_support = build_directory / support_source.name
        copy_ascii_source(support_source, local_support)
        local_sources.append(local_support)
    local_sources.append(local_source)
    if re.search(r"\bcall\s+dsyev\b", source_text, flags=re.IGNORECASE):
        local_dsyev = build_directory / INTERNAL_DSYEV.name
        copy_ascii_source(INTERNAL_DSYEV, local_dsyev)
        local_sources.append(local_dsyev)
    return tuple(local_sources)


def build_surface(
    source: SurfaceSource,
    work_root: Path,
    output_root: Path,
    log_root: Path,
    python: str,
    backend: str,
    debug: bool,
) -> BuildResult:
    """Build one surface in isolation and copy out only its extension."""

    started = time.monotonic()
    build_directory = work_root / source.system_name / source.surface_name
    build_directory.mkdir(parents=True, exist_ok=True)
    write_f2py_kind_map(build_directory)
    local_sources = normalized_sources(source, build_directory)
    environment = os.environ.copy()
    environment["PATH"] = "{}{}{}".format(
        Path(python).absolute().parent,
        os.pathsep,
        environment.get("PATH", ""),
    )
    signature_command = []
    signature_output = ""
    if not any(path.suffix == ".pyf" for path in local_sources):
        signature_path, signature_command, signature_process = (
            generate_f2py_signature(
                source, build_directory, python, environment
            )
        )
        signature_output = "$ {}\n\n{}{}\n".format(
            shlex.join(signature_command),
            signature_process.stdout,
            signature_process.stderr,
        )
        if signature_process.returncode == 0:
            local_sources = (signature_path,) + tuple(local_sources)
        else:
            log_path = (
                log_root / source.system_name
                / (source.surface_name + ".log")
            )
            log_path.parent.mkdir(parents=True, exist_ok=True)
            log_path.write_text(signature_output)
            return BuildResult(
                system_name=source.system_name,
                surface_name=source.surface_name,
                source_path=str(source.path.relative_to(REPOSITORY_ROOT)),
                entry_point=source.entry_point or "",
                passed=False,
                skipped=False,
                artifact_path=None,
                log_path=str(log_path),
                command=signature_command,
                duration_seconds=time.monotonic()-started,
            )
    command = f2py_command(
        source, local_sources, python, backend, debug
    )
    process = subprocess.run(
        command,
        cwd=build_directory,
        capture_output=True,
        text=True,
        env=environment,
    )
    log_path = log_root / source.system_name / (source.surface_name + ".log")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(
        "{}$ {}\n\n{}{}".format(
            signature_output,
            shlex.join(command),
            process.stdout,
            process.stderr,
        )
    )

    artifact_path = None
    candidates = sorted(build_directory.glob(source.surface_name + ".*.so"))
    candidates.extend(
        sorted(build_directory.glob(source.surface_name + ".*.pyd"))
    )
    passed = process.returncode == 0 and len(candidates) == 1
    if passed:
        destination_directory = output_root / source.system_name
        destination_directory.mkdir(parents=True, exist_ok=True)
        destination = destination_directory / candidates[0].name
        shutil.copy2(candidates[0], destination)
        artifact_path = str(destination)

    return BuildResult(
        system_name=source.system_name,
        surface_name=source.surface_name,
        source_path=str(source.path.relative_to(REPOSITORY_ROOT)),
        entry_point=source.entry_point or "",
        passed=passed,
        skipped=False,
        artifact_path=artifact_path,
        log_path=str(log_path),
        command=command,
        duration_seconds=time.monotonic()-started,
    )


def existing_result(
    source: SurfaceSource, output_root: Path, log_root: Path
) -> Optional[BuildResult]:
    """Return a successful result when exactly one prior artifact exists."""

    output_directory = output_root / source.system_name
    candidates = sorted(output_directory.glob(source.surface_name + ".*.so"))
    candidates.extend(
        sorted(output_directory.glob(source.surface_name + ".*.pyd"))
    )
    if len(candidates) != 1:
        return None
    return BuildResult(
        system_name=source.system_name,
        surface_name=source.surface_name,
        source_path=str(source.path.relative_to(REPOSITORY_ROOT)),
        entry_point=source.entry_point or "",
        passed=True,
        skipped=True,
        artifact_path=str(candidates[0]),
        log_path=str(
            log_root / source.system_name / (source.surface_name + ".log")
        ),
        command=[],
        duration_seconds=0.0,
    )


def missing_build_tools(python: str, backend: str) -> Sequence[str]:
    """Return missing executables or Python packages for an f2py build."""

    missing = []
    numpy_check = subprocess.run(
        [python, "-c", "import numpy"],
        capture_output=True,
        text=True,
    )
    if numpy_check.returncode:
        missing.append("numpy for {}".format(python))
    compiler = os.environ.get("FC", "gfortran")
    if shutil.which(compiler) is None:
        missing.append(compiler)
    if backend == "meson":
        for executable in ("meson", "ninja"):
            if shutil.which(executable) is None:
                missing.append(executable)
    return tuple(missing)


def main() -> int:
    """Build selected surfaces and fail when any extension does not build."""

    parser = argparse.ArgumentParser()
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--backend", choices=("meson", "distutils"), default="meson")
    parser.add_argument("--debug", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--system")
    parser.add_argument("--surface")
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--log-root", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    missing = missing_build_tools(args.python, args.backend)
    if missing:
        parser.error(
            "build toolchain is incomplete; missing: {}. "
            "Create or update the environment with "
            "'conda env update --file environment.yml --prune'.".format(
                ", ".join(missing)
            )
        )

    surfaces = select_surfaces(args.system, args.surface)
    if not surfaces:
        parser.error("no callable surfaces matched the requested scope")
    output_root = (args.output_root or (REPOSITORY_ROOT / "chempotpy")).resolve()
    log_root = (args.log_root or (REPOSITORY_ROOT / "build" / "pes-logs")).resolve()
    report_path = args.report or (REPOSITORY_ROOT / "build" / "pes-build.json")

    existing_results = []
    if args.resume:
        for source in surfaces:
            result = existing_result(source, output_root, log_root)
            if result is not None:
                existing_results.append(result)
        existing_keys = {
            (result.system_name, result.surface_name)
            for result in existing_results
        }
        surfaces = tuple(
            source for source in surfaces
            if (source.system_name, source.surface_name) not in existing_keys
        )

    with tempfile.TemporaryDirectory(prefix="chempotpy-f2py-build-") as tmp:
        work_root = Path(tmp)
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=args.jobs
        ) as executor:
            futures = [
                executor.submit(
                    build_surface,
                    source,
                    work_root,
                    output_root,
                    log_root,
                    args.python,
                    args.backend,
                    args.debug,
                )
                for source in surfaces
            ]
            results = existing_results + [
                future.result() for future in futures
            ]

    results.sort(key=lambda item: (item.system_name, item.surface_name))
    failures = [result for result in results if not result.passed]
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(
        json.dumps(
            [asdict(result) for result in results], indent=2, sort_keys=True
        )
        + "\n"
    )
    print("pes_extensions_built: {}".format(len(results) - len(failures)))
    print("pes_extensions_skipped: {}".format(
        sum(result.skipped for result in results)
    ))
    print("pes_extensions_failed: {}".format(len(failures)))
    print("build_report: {}".format(report_path))
    for failure in failures:
        print("FAIL {}/{} ({})".format(
            failure.system_name,
            failure.surface_name,
            failure.log_path,
        ))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
