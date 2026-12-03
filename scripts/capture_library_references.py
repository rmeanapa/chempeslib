#!/usr/bin/env python3
"""Capture deterministic outputs from the remaining CHEMPOTPY interfaces."""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT))

from scripts.build_pes import (
    INTERNAL_DSYEV,
    SUPPORT_SOURCES,
    core_fortran_dependencies,
)
ENTRY_PATTERN = re.compile(
    r"^\s*(?:recursive\s+)?subroutine\s+(pes|dpem)\s*\((.*?)\)",
    flags=re.IGNORECASE | re.MULTILINE | re.DOTALL,
)
INTEGER_PATTERN = r"\b{}\s*=\s*(\d+)"
SYSTEM_GEOMETRIES = {
    "ClH4N": (
        (
            (-2.44545420, 0.12811976, -0.93276448),
            (-2.44543438, 0.74374336, 0.57734172),
            (-2.44544329, -0.87185908, 0.35543417),
            (-0.26925010, -0.00000100, -0.00000559),
            (-2.07231729, -0.00000018, -0.00000040),
            (1.04904520, -0.00000002, -0.00000001),
        ),
        (
            (0.14020902, 0.38496901, -1.15143289),
            (-0.65199458, -0.84606666, -0.69416028),
            (0.88794601, -1.11246409, -0.49814900),
            (-0.06284239, 0.53742780, 1.02888919),
            (0.06897034, -0.32552700, -0.41193772),
            (-0.32164788, 1.45437974, 1.93499276),
        ),
    ),
    "ClH6NO": (
        (
            (0.00883813, 0.97863525, -0.00101969),
            (-1.13506267, 2.02376249, -0.85341998),
            (-1.65912992, 0.72793883, 0.07471686),
            (-1.07304449, 2.12564962, 0.80359859),
            (-1.91665036, -1.96100062, 0.36822612),
            (-0.64313035, -1.17333370, -0.02083230),
            (-0.99252496, 1.50663144, 0.00599641),
            (1.32372937, -0.15951344, 0.00054724),
            (-1.62067112, -1.14176402, -0.02983945),
        ),
        (
            (-0.88990787, 1.76967073, -1.97108982),
            (-0.76828505, 2.08146196, -0.67224849),
            (0.09598242, 3.03274512, -1.83735778),
            (0.67137492, 1.31818464, -1.41913118),
            (-1.84919857, -0.83423143, -0.29276422),
            (-0.45279069, -0.76810798, -0.63953689),
            (-0.09200021, 1.85938399, -1.50393822),
            (1.79052134, -0.10535312, -1.13502985),
            (-1.47836454, -0.41060658, -0.92589926),
        ),
    ),
    "ClH2p": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (1.302070000000, 0.000000000000, 0.000000000000),
            (-0.096305210155, 1.298503000958, 0.000000000000),
        ),
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (1.150000000000, 0.000000000000, 0.000000000000),
            (-0.775000000000, 1.342339375865, 0.000000000000),
        ),
    ),
    "H2SiN": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 0.000000000000, 1.693367073741),
            (1.323243558677, 0.000000000000, -0.605592410887),
            (-1.121709273222, -0.530262965273, -0.903122000931),
        ),
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 0.000000000000, 1.645916022464),
            (1.247308386183, 0.000000000000, -0.787043231759),
            (-1.247308603020, 0.000000000000, -0.787042834765),
        ),
    ),
    "H2NSi": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 0.000000000000, 1.640449352686),
            (0.868708094504, 0.000000000000, -0.451379947259),
            (-0.756501156717, -0.268958728891, -0.648209572549),
        ),
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 0.000000000000, 1.707241721945),
            (0.834823922885, 0.000000000000, -0.568344947383),
            (-0.834823922885, 0.000000000000, -0.568344947383),
        ),
    ),
    "HNNHp": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 0.000000000000, 1.164189863197),
            (0.867902377236, 0.000000000000, -0.507590801571),
            (0.459955435385, 0.716338147862, 1.455021564397),
        ),
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 0.000000000000, 1.164189863197),
            (0.866953203092, 0.000000000000, -0.607047135143),
            (-0.866953203092, 0.000000000000, 1.771236998340),
        ),
    ),
    "H2O": (
        (
            (0.0000000000000000, 0.0000000000000000, 0.0000000000000000),
            (0.9525189789792000, 0.0000000000000000, 0.0000000000000000),
            (-0.2043912901890507, 0.8760745537651107, 0.0000000000000000),
        ),
        (
            (0.0000000000000000, 0.0000000000000000, 0.0000000000000000),
            (0.9582306476741533, 0.0000000000000000, 0.0000000000000000),
            (-0.2391937287886171, 0.9278967260693535, 0.0000000000000000),
        ),
    ),
    "C4H4N2O2": (
        (
            (-1.2003406043351132, -1.1051003483358255, -0.0000402174680013),
            (0.0028998911137811, -1.7029605273907522, -0.0000597970247915),
            (1.1708305080119168, -0.9849003908468085, 0.0001799202515850),
            (1.2180103605723880, 0.4037198774682285, 0.0003302065793795),
            (-0.0324798388287696, 0.9867403400078699, 0.0003698948701703),
            (-1.2868303859808459, 0.3472000471416555, -0.0000100543670003),
            (-2.3080804885971324, 1.0040301470079742, -0.0001598115175843),
            (2.2587008463724296, 1.0241902111980687, -0.0003900036041709),
            (2.0658205157240364, -1.4447802581384401, -0.0002799347443778),
            (-2.1166104152148391, -1.6708304746981522, -0.0002301920865866),
            (0.1198501713528473, -2.7770505620114885, -0.0002598260103771),
            (-0.0448599396694465, 1.9967507186722020, 0.0000402174680013),
        ),
        (
            (-1.2053406043351131, -1.1051003483358255, -0.0000402174680013),
            (0.0028998911137811, -1.7029605273907522, -0.0000597970247915),
            (1.1708305080119168, -0.9849003908468085, 0.0001799202515850),
            (1.2180103605723880, 0.4037198774682285, 0.0003302065793795),
            (-0.0324798388287696, 0.9867403400078699, 0.0003698948701703),
            (-1.2868303859808459, 0.3472000471416555, -0.0000100543670003),
            (-2.3080804885971324, 1.0040301470079742, -0.0001598115175843),
            (2.2587008463724296, 1.0241902111980687, -0.0003900036041709),
            (2.0658205157240364, -1.4447802581384401, 0.0097200652556222),
            (-2.1166104152148391, -1.6708304746981522, -0.0002301920865866),
            (0.1198501713528473, -2.7770505620114885, -0.0002598260103771),
            (-0.0448599396694465, 1.9967507186722020, 0.0000402174680013),
        ),
    ),
    "HNO2": (
        (
            (0.0000000000000000, 0.0000000000000000, 0.0000000000000000),
            (0.0000000000000000, 0.0000000000000000, 1.4270494274425876),
            (0.9440808579925541, 0.0000000000000000, -0.1981125744267947),
            (-1.0958702658812893, 0.0000000000000001, 1.8404208701906195),
        ),
        (
            (0.0000000000000000, 0.0000000000000000, 0.0000000000000000),
            (0.0000000000000000, 0.0000000000000000, 1.3923839929406758),
            (0.9439021589655923, 0.0000000000000000, -0.2425033624082189),
            (1.0884660395411270, 0.0000000000000000, 1.8582404505652426),
        ),
    ),
    "NO3": (
        (
            (0.0015614251358838, 0.0000000000000000, -0.0019978712489360),
            (0.0005030397878308, 0.0000000000000000, 1.2603642882606194),
            (1.0921863571636212, 0.0000000000000000, -0.6318080887291470),
            (-1.0940563784109214, 0.0000000000000000, -0.6268071224268845),
        ),
        (
            (-0.1496350047202703, -0.2208506040860487, -0.0058196089387161),
            (-0.0482074736064347, -0.0711507958137626, 1.1785574631566893),
            (1.2037372820451289, -0.0711507958137626, -0.4295834781191990),
            (-1.0245287937634324, 0.3356497542516530, -0.7438790897794574),
        ),
    ),
    "CNH": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (1.153214935972, 0.000000000000, 0.000000000000),
            (-1.065578263554, 0.000000000000, 0.000000000000),
        ),
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (1.200000000000, 0.000000000000, 0.000000000000),
            (0.200000000000, 1.100000000000, 0.150000000000),
        ),
    ),
    "HOO": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (1.201750245245, 0.000000000000, 0.000000000000),
            (0.458108248267, 1.111026145856, 0.000000000000),
        ),
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (3.993720008475, 0.000000000000, 0.000000000000),
            (5.201272202537, 0.000000000000, 0.000000000000),
        ),
    ),
    "CH2p": (
        (
            (-0.3700000, 0.0000000, 0.0000000),
            (0.3700000, 0.0000000, 0.0000000),
            (2.2000000, 0.2000000, 0.0000000),
        ),
        (
            (-0.4500000, -0.0500000, 0.0200000),
            (0.4500000, 0.1000000, -0.0300000),
            (0.2000000, 1.2500000, 0.4000000),
        ),
    ),
    "HNi": (
        ((13.703461917033211, 13.665662788884053, 0.9400303968103616),),
        ((13.703461917033211, 12.946415707856860, 1.0107284721390400),),
    ),
    "Aln": (
        (
            (0.00, 0.00, 0.00),
            (2.80, 0.20, 0.10),
            (0.40, 3.10, 0.30),
            (0.20, 0.60, 3.30),
            (3.00, 3.20, 0.40),
        ),
        (
            (0.15, -0.20, 0.35),
            (2.45, 0.65, -0.10),
            (-0.55, 2.70, 0.80),
            (0.90, -0.75, 3.05),
            (2.85, 2.25, 0.55),
        ),
    ),
    "NH3": (
        (
            (0.00, 0.00, 0.00),
            (0.94, 0.00, 0.35),
            (-0.47, 0.814, 0.35),
            (-0.47, -0.814, 0.35),
        ),
        (
            (0.02, -0.01, 0.03),
            (0.98, 0.05, 0.30),
            (-0.42, 0.86, 0.42),
            (-0.51, -0.76, 0.36),
        ),
    ),
    "BrNH3": (
        (
            (0.950999226251, -2.275103062706, 0.000000000000),
            (0.000036581208, -1.911323675957, 0.000000000000),
            (-0.475426788697, -2.275149957209, 0.823547442006),
            (-0.475426788697, -2.275149957209, -0.823547442006),
            (-0.000047229368, 0.623510475516, 0.000000000000),
        ),
        (
            (0.801987508053, 0.000264144166, -0.104021611012),
            (2.311699738119, 0.000229496793, -0.091198801400),
            (2.671500491177, -0.826849991202, 0.375917899468),
            (2.671532268383, 0.826882491691, 0.376647759765),
            (-0.668024515230, 0.000305862865, -0.134663049490),
        ),
    ),
    "H5O2p": (
        (
            (-1.1962131, 0.0000000, 0.0000000),
            (1.1962131, 0.0000000, 0.0000000),
            (0.0000000, 0.0000000, 0.0000000),
            (-1.6321110, 0.7820072, 0.3711158),
            (-1.6321110, -0.7820072, 0.3711158),
            (1.6321110, -0.7820072, -0.3711158),
            (1.6321110, 0.7820072, -0.3711158),
        ),
        (
            (-1.2250000, 0.0200000, -0.0150000),
            (1.1800000, -0.0150000, 0.0250000),
            (-0.0300000, 0.0600000, 0.0200000),
            (-1.6900000, 0.7350000, 0.4050000),
            (-1.5800000, -0.8250000, 0.3350000),
            (1.6850000, -0.7450000, -0.4050000),
            (1.5900000, 0.8300000, -0.3300000),
        ),
    ),
    "H3O2m": (
        (
            (0.03842203851900558, 1.4808389224421188, 0.049712600525577105),
            (-0.03337430706775215, -1.5428955339226136, 0.041331756453586506),
            (0.018137390138232436, 1.9377887355189682, -0.55364107298744913),
            (0.46931880119610492, 0.070996002098214675, 0.0036336588174656417),
            (0.078650021271523096, -1.0238996929094801, -0.89493391492780194),
        ),
        (
            (0.0055596521929615842, 1.2685330255718661, 0.055864179762708993),
            (-0.028323257675388621, -1.2737930470446732, 0.035975795152507518),
            (0.044621915760143821, 1.4556659625365407, -0.87060763855909429),
            (0.41416107300947214, 0.079027853799851513, 0.011853887022511927),
            (-0.069913305525441657, -1.4511785397911277, -0.59881163967948503),
        ),
    ),
    "PO2": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (0.563500000000, 1.363500000000, 0.000000000000),
            (0.563500000000, -1.363500000000, 0.000000000000),
        ),
        (
            (-1.888800000000, -2.107400000000, 0.000000000000),
            (-1.304800000000, -0.122800000000, 0.000000000000),
            (0.157700000000, -0.476700000000, 0.000000000000),
        ),
    ),
    "CNO": (
        (
            (0.000000000000, 0.000000000000, 0.000000000000),
            (1.200000000000, 0.000000000000, 0.000000000000),
            (0.200000000000, 1.100000000000, 0.000000000000),
        ),
        (
            (-0.600000000000, 0.000000000000, 0.000000000000),
            (0.650000000000, 0.100000000000, 0.000000000000),
            (0.100000000000, 1.500000000000, 0.000000000000),
        ),
    ),
    "HeH2p_RKHS": (
        (
            (-0.529177210544, 0.000000000000, 0.000000000000),
            (0.529177210544, 0.000000000000, 0.000000000000),
            (0.000000000000, 1.800000000000, 0.000000000000),
        ),
        (
            (-0.580000000000, 0.050000000000, 0.000000000000),
            (0.580000000000, -0.050000000000, 0.000000000000),
            (1.400000000000, 0.800000000000, 0.200000000000),
        ),
    ),
    "NeH2p": (
        (
            (-0.529177210544, 0.000000000000, 0.000000000000),
            (0.529177210544, 0.000000000000, 0.000000000000),
            (0.000000000000, 2.000000000000, 0.000000000000),
        ),
        (
            (-0.580000000000, 0.050000000000, 0.000000000000),
            (0.580000000000, -0.050000000000, 0.000000000000),
            (1.600000000000, 0.900000000000, 0.200000000000),
        ),
    ),
    "N2O_RKHS": (
        (
            (-1.130000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 0.000000000000, 0.000000000000),
            (1.190000000000, 0.000000000000, 0.000000000000),
        ),
        (
            (-0.600000000000, 0.000000000000, 0.000000000000),
            (0.600000000000, 0.000000000000, 0.000000000000),
            (1.400000000000, 0.900000000000, 0.000000000000),
        ),
    ),
    "NO2_RKHS": (
        (
            (-0.605000000000, 0.000000000000, 0.000000000000),
            (0.605000000000, 0.000000000000, 0.000000000000),
            (0.000000000000, 1.600000000000, 0.000000000000),
        ),
        (
            (-1.000000000000, 0.500000000000, 0.000000000000),
            (1.000000000000, -0.500000000000, 0.000000000000),
            (0.000000000000, 1.200000000000, 0.000000000000),
        ),
    ),
    "N3p": (
        (
            (-0.6085537921256, 0.0000000000000, 0.0000000000000),
            (0.6085537921256, 0.0000000000000, 0.0000000000000),
            (2.3722358917271, 0.2075437477354, 0.0000000000000),
        ),
        (
            (-0.6614715131800, 0.0000000000000, 0.0000000000000),
            (0.6614715131800, 0.0000000000000, 0.0000000000000),
            (2.2376876392632, 0.8144516942772, 0.0000000000000),
        ),
    ),
    "CH3CN": (
        (
            (-0.886891000000000, -0.512047000000000, -1.564677000000000),
            (0.886891000000000, -0.512047000000000, -1.564677000000000),
            (0.000000000000000, 1.024094000000000, -1.564677000000000),
            (0.000000000000000, 0.000000000000000, 0.266379000000000),
            (0.000000000000000, 0.000000000000000, -1.196440000000000),
            (0.000000000000000, 0.000000000000000, 1.424514000000000),
        ),
        (
            (-0.889918209981232, -0.513164661992796, -1.560719567013507),
            (0.890848432986494, -0.514193291672002, -1.565828613266660),
            (-0.002146291672002, 1.021090051012913, -1.568299313448027),
            (-0.001151613266660, -0.003622313448026, 0.268584706724967),
            (0.003651781002911, -0.003952126496371, -1.193459547358082),
            (-0.003622313448026, -0.003967115413772, 1.421440981354705),
        ),
    ),
    "H4O": (
        (
            (0.542238000000000, -0.168953000000000, -0.271461000000000),
            (-1.082073000000000, 0.414928000000000, -0.586476000000000),
            (-1.150950000000000, -0.409309000000000, 0.120946000000000),
            (-2.017906000000000, -0.242762000000000, -0.606477000000000),
            (-0.174842000000000, 0.287993000000000, 0.191434000000000),
        ),
        (
            (0.539210790018768, -0.170070661992796, -0.267503567013506),
            (-1.078115567013507, 0.412781708327998, -0.587627613266660),
            (-1.153096291672002, -0.412312948987087, 0.117323686551974),
            (-2.019057613266660, -0.246384313448026, -0.604271293275033),
            (-0.171190218997089, 0.284040873503629, 0.194414452641917),
        ),
    ),
    "H4S2": (
        (
            (0.831320350000000, -0.998790070000000, -2.120899430000000),
            (0.903111200000000, 0.933327160000000, -2.131412310000000),
            (-0.143681200000000, 0.006450000000000, 0.765582780000000),
            (-1.269589700000000, 0.006067850000000, 2.340306640000000),
            (-0.056356490000000, 0.001961580000000, -2.057703720000000),
            (0.046259460000000, -0.000297030000000, 2.093746300000000),
        ),
        (
            (0.828293140018768, -0.999907731992796, -2.116941997013507),
            (0.907068632986494, 0.931180868327998, -2.132563923266660),
            (-0.145827491672002, 0.003446051012913, 0.761960466551973),
            (-1.270741313266660, 0.002445536551974, 2.342512346724967),
            (-0.052704708997089, -0.001990546496371, -2.054723267358083),
            (0.042637146551974, -0.004264145413772, 2.090673281354705),
        ),
    ),
    "CH5O": (
        (
            (-1.640804908700000, -0.000059444500000, -1.531768479900000),
            (-0.818272979500000, 0.000098562000000, -1.255404597500000),
            (0.861813368500000, 0.000145193600000, 1.288295391600000),
            (-0.648863515300000, -0.896359876400000, 1.044962382200000),
            (-0.649093843800000, 0.896238824200000, 1.044896789300000),
            (-0.094653664900000, -0.000000458100000, 0.758118760400000),
            (0.253452948900000, -0.000003641300000, -0.606362632900000),
        ),
        (
            (-1.643832118681232, -0.001177106492796, -1.527811046913506),
            (-0.814315546513506, -0.002047729672002, -1.256556210766660),
            (0.859667076827998, -0.002858755387087, 1.284673078151974),
            (-0.650015128566660, -0.899982189848027, 1.047168088924967),
            (-0.645442062797089, 0.892286697703629, 1.047877241941918),
            (-0.098275978348026, -0.003967573513772, 0.755045741754705),
            (0.254536572053231, -0.003669727491663, -0.608448836908348),
        ),
    ),
    "NH4m": (
        (
            (0.000013266500000, 0.801251354400000, 0.863406182500000),
            (0.000013266900000, -0.801228146500000, 0.863438281000000),
            (0.000002383500000, -0.000001956400000, -1.978205978000000),
            (0.000004042600000, -0.000002159600000, -2.743585073100000),
            (-0.000002371800000, -0.000001373900000, 0.215520177000000),
        ),
        (
            (-0.003013943481232, 0.800133692407204, 0.867363615486494),
            (0.003970699886494, -0.803374438172002, 0.862286667733340),
            (-0.002143908172002, -0.003005905387087, -1.981828291448027),
            (-0.001147570666660, -0.003624473048026, -2.741379366375034),
            (0.003649409202911, -0.003953500396371, 0.218500629641917),
        ),
    ),
    "CH4_MRCI_2015": (
        (
            (0.000000000000000, 0.000000000000000, 1.070000000000000),
            (0.000000000000000, -1.008805670000000, -0.356666670000000),
            (-0.873651340000000, 0.504402840000000, -0.356666670000000),
            (0.873651340000000, 0.504402840000000, -0.356666670000000),
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
        ),
        (
            (-0.003027209981232, -0.001117661992796, 1.073957432986494),
            (0.003957432986494, -1.010951961672002, -0.357818283266660),
            (-0.875797631672002, 0.501398891012913, -0.360288983448027),
            (0.872499726733340, 0.500780526551974, -0.354460963275033),
            (0.003651781002911, -0.003952126496371, 0.002980452641917),
        ),
    ),
    "H4SiCl": (
        (
            (0.000000000000000, 0.000000000000000, 1.471027110000000),
            (1.326144910000000, 0.000000000000000, -0.636636280000000),
            (-1.309435040000000, -0.491240880000000, -0.822102980000000),
            (-0.596755580000000, 1.342135900000000, -0.375832000000000),
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (-0.377522250000000, -2.240896840000000, -0.238615330000000),
        ),
        (
            (-0.003027209981232, -0.001117661992796, 1.474984542986494),
            (1.330102342986494, -0.002146291672002, -0.637787893266660),
            (-1.311581331672002, -0.494244828987087, -0.825725293448027),
            (-0.597907193266660, 1.338513586551974, -0.373626293275033),
            (0.003651781002911, -0.003952126496371, 0.002980452641917),
            (-0.381144563448026, -2.244863955413772, -0.241688348645295),
        ),
    ),
    "C3H": (
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.058354421806000, 0.000000000000000, 0.000000000000000),
            (2.381297449063500, 0.000000000000000, 0.000000000000000),
            (3.704240476321000, 0.000000000000000, 0.000000000000000),
        ),
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.031895561260850, 0.105835442180600, 0.000000000000000),
            (2.275462001000000, 0.423341768722400, 0.079376581635450),
            (3.439651870869500, -0.158753163270900, 0.132294302725750),
        ),
    ),
    "C4": (
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.335414408234011, 0.000000000000000, 0.000000000000000),
            (2.623716482753560, 0.000000000000000, 0.000000000000000),
            (3.959130890987571, 0.000000000000000, 0.000000000000000),
        ),
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.269, 0.053, 0.000000000000000),
            (2.540, 0.370, 0.079000000000000),
            (3.757, -0.106, 0.159000000000000),
        ),
    ),
    "SiC2": (
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.270025306167200, 0.000000000000000, 0.000000000000000),
            (0.702212130000000, 1.482499080000000, 0.000000000000000),
        ),
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.322943027257500, 0.000000000000000, 0.000000000000000),
            (0.661471513628750, 1.325729500000000, 0.105835442180600),
        ),
    ),
    "C3": (
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.293838279780080, 0.000000000000000, 0.000000000000000),
            (-1.293838279780080, 0.000000000000000, 0.000000000000000),
        ),
        (
            (0.000000000000000, 0.000000000000000, 0.000000000000000),
            (1.402319607941600, 0.000000000000000, 0.000000000000000),
            (-0.898103586574204, 1.076991286222890, 0.000000000000000),
        ),
    ),
}
SYSTEM_GEOMETRIES["N3_RKHS"] = SYSTEM_GEOMETRIES["N3p"]
SURFACE_GEOMETRY_SYSTEMS = {
    ("CH4", "CH4_MRCI_PIPNN_2015"): "CH4_MRCI_2015",
    ("HeH2p", "HeH2p_FCI_RKHS_2019"): "HeH2p_RKHS",
    ("HeH2p", "HeH2p_MRCIQ_LR_RKHS_2019"): "HeH2p_RKHS",
    ("HeH2p", "HeH2p_MP2_RKHS_2023"): "HeH2p_RKHS",
    ("N2O", "N2O_3Ap_RKHS_2020"): "N2O_RKHS",
    ("N2O", "N2O_3App_RKHS_2020"): "N2O_RKHS",
    ("N3", "N3_4App_RKHS_2024"): "N3_RKHS",
    ("NO2", "NO2_2Ap_RKHS_2020"): "NO2_RKHS",
    ("NO2", "NO2_2App_RKHS_2020"): "NO2_RKHS",
    ("NO2", "NO2_4Ap_RKHS_2020"): "NO2_RKHS",
}
REGRESSION_GEOMETRY_NAMES = (
    "primary_start",
    "primary_end",
    "primary_midpoint",
    "near_start_distortion_minus",
    "near_start_distortion_plus",
    "near_start_midpoint",
    "near_end_contracted",
    "near_end_expanded",
    "near_end_midpoint",
)
RUNTIME_CHECK_FLAGS = (
    "-fbacktrace",
    "-fcheck=all",
    "-finit-integer=-777777",
    "-finit-real=snan",
)
REGRESSION_GEOMETRY_COUNT = len(REGRESSION_GEOMETRY_NAMES)
BASELINE_VERSION = 5


@dataclass(frozen=True)
class CaptureResult:
    """Hold one source's reference record or diagnostic."""

    key: str
    record: Optional[dict]
    error: str


def interface_signature(source_text: str) -> tuple[str, str]:
    """Return the entry point and normalized historical argument signature."""

    match = ENTRY_PATTERN.search(source_text)
    if match is None:
        raise ValueError("no pes or dpem entry point")
    arguments = re.sub(r"[&\s]+", "", match.group(2)).lower()
    return match.group(1).lower(), arguments


def integer_parameter(source_text: str, name: str) -> int:
    """Read one integer parameter from a historical wrapper."""

    match = re.search(INTEGER_PATTERN.format(name), source_text, re.IGNORECASE)
    if match is None:
        raise ValueError("missing {} parameter".format(name))
    return int(match.group(1))


def first_integer_parameter(source_text: str, *names: str) -> int:
    """Return the first named integer parameter present in a wrapper."""

    for name in names:
        try:
            return integer_parameter(source_text, name)
        except ValueError:
            continue
    raise ValueError("missing {} parameter".format(" or ".join(names)))


def coordinates(
    natoms: int,
    geometry_index: int,
    geometry_variant: str = "",
    system_name: str = "",
) -> tuple[tuple[float, ...], ...]:
    """Return one deterministic geometry inside the two-point test envelope."""

    system_geometries = SYSTEM_GEOMETRIES.get(system_name)
    if system_geometries is not None:
        first_points, second_points = system_geometries
        if len(first_points) != natoms or len(second_points) != natoms:
            raise ValueError(
                "{} regression geometries do not contain {} atoms".format(
                    system_name, natoms
                )
            )
    else:
        first_points = []
        second_points = []
        for index in range(natoms):
            first_points.append((
                0.93*(index % 4) + 0.07*(index//4),
                1.07*((index//4) % 4) + 0.11*(index % 3),
                0.89*(index//16) + 0.13*((2*index + 1) % 5),
            ))
            second_point = (
                1.01*(index % 3) + 0.17*((index//3) % 2),
                0.97*((index//3) % 3) + 0.09*((3*index + 2) % 4),
                1.13*(index//9) + 0.15*((index + 3) % 6),
            )
            if geometry_variant == "torsion":
                second_point = (
                    second_point[0],
                    second_point[1],
                    second_point[2] + 0.017*index*index,
                )
            second_points.append(second_point)
    if not 1 <= geometry_index <= REGRESSION_GEOMETRY_COUNT:
        raise ValueError(
            "geometry index must be between 1 and {}".format(
                REGRESSION_GEOMETRY_COUNT
            )
        )

    def interpolate(first_weight: float) -> tuple[tuple[float, ...], ...]:
        second_weight = 1.0-first_weight
        return tuple(
            tuple(
                first_weight*first_coordinate
                + second_weight*second_coordinate
                for first_coordinate, second_coordinate in zip(first, second)
            )
            for first, second in zip(first_points, second_points)
        )

    primary_start = interpolate(1.00)
    primary_end = interpolate(0.00)
    primary_midpoint = interpolate(0.50)
    near_start_midpoint = interpolate(0.75)
    near_end_midpoint = interpolate(0.25)
    raw_offsets = tuple(
        (
            float(index % 3-1),
            float((2*index+1) % 3-1),
            float((3*index+2) % 5-2),
        )
        for index in range(natoms)
    )
    offset_means = tuple(
        sum(offset[axis] for offset in raw_offsets)/natoms
        for axis in range(3)
    )
    amplitudes = (0.020, 0.015, 0.012)
    offsets = tuple(
        tuple(
            amplitudes[axis]*(offset[axis]-offset_means[axis])
            for axis in range(3)
        )
        for offset in raw_offsets
    )
    near_start_minus = tuple(
        tuple(
            coordinate-offset
            for coordinate, offset in zip(point, displacement)
        )
        for point, displacement in zip(near_start_midpoint, offsets)
    )
    near_start_plus = tuple(
        tuple(
            coordinate+offset
            for coordinate, offset in zip(point, displacement)
        )
        for point, displacement in zip(near_start_midpoint, offsets)
    )
    centroid = tuple(
        sum(point[axis] for point in near_end_midpoint)/natoms
        for axis in range(3)
    )

    def radial_scale(factor: float) -> tuple[tuple[float, ...], ...]:
        return tuple(
            tuple(
                centroid[axis]+factor*(point[axis]-centroid[axis])
                for axis in range(3)
            )
            for point in near_end_midpoint
        )

    geometries = (
        primary_start,
        primary_end,
        primary_midpoint,
        near_start_minus,
        near_start_plus,
        near_start_midpoint,
        radial_scale(0.97),
        radial_scale(1.03),
        near_end_midpoint,
    )
    return geometries[geometry_index-1]


def assignments(
    natoms: int,
    geometry_index: int,
    array_name: str,
    geometry_variant: str = "",
    system_name: str = "",
) -> str:
    """Return coordinate assignments for a Fortran driver."""

    def literal(value: float) -> str:
        return "{:.17e}".format(value).replace("e", "d")

    return "\n".join(
        "    {}({},:) = [{}, {}, {}]".format(
            array_name,
            index,
            literal(point[0]),
            literal(point[1]),
            literal(point[2]),
        ).replace("e+", "e+").replace("e-", "e-").replace("ed", "d")
        for index, point in enumerate(coordinates(
            natoms,
            geometry_index,
            geometry_variant,
            system_name,
        ), 1)
    )


def standard_driver(
    entry_point: str,
    signature: str,
    natoms: int,
    nstates: int,
    data_path: Path,
    system_name: str,
) -> str:
    """Create a driver for one of the historical public signatures."""

    arguments = signature.split(",")
    if entry_point == "pes" and len(arguments) == 5:
        declarations = """    real(8) :: x({natoms},3), p({nstates})
    real(8) :: g({nstates},{natoms},3)
    real(8) :: d({nstates},{nstates},{natoms},3)""".format(
            natoms=natoms, nstates=nstates
        )
        call = "call pes( x, 0, p, g, d )"
        writes = "\n".join(
            "    write(*,'(A,1X,I0,1X,ES26.17E3)') "
            "'CHEMPOTPY_REF', {0}, p({0})".format(index)
            for index in range(1, nstates + 1)
        )
        coordinate_name = "x"
    elif (
        entry_point == "pes"
        and len(arguments) == 6
        and arguments[2] == "path"
    ):
        declarations = """    real(8) :: x({natoms},3), p({nstates})
    real(8) :: g({nstates},{natoms},3)
    real(8) :: d({nstates},{nstates},{natoms},3)
    character(len=1024) :: data_path""".format(
            natoms=natoms, nstates=nstates
        )
        call = "call pes( x, 0, data_path, p, g, d )"
        writes = "\n".join(
            "    write(*,'(A,1X,I0,1X,ES26.17E3)') "
            "'CHEMPOTPY_REF', {0}, p({0})".format(index)
            for index in range(1, nstates + 1)
        )
        coordinate_name = "x"
    elif entry_point == "pes" and len(arguments) == 6:
        natoms = 5
        declarations = """    real(8) :: x(10000,3), p({nstates})
    real(8) :: g({nstates},{natoms},3)
    real(8) :: d({nstates},{nstates},{natoms},3)""".format(
            natoms=natoms, nstates=nstates
        )
        call = "call pes( x, 5, 0, p, g, d )"
        writes = "\n".join(
            "    write(*,'(A,1X,I0,1X,ES26.17E3)') "
            "'CHEMPOTPY_REF', {0}, p({0})".format(index)
            for index in range(1, nstates + 1)
        )
        coordinate_name = "x"
    elif entry_point == "dpem" and len(arguments) == 4:
        declarations = """    real(8) :: x({natoms},3)
    real(8) :: u({nstates},{nstates})
    real(8) :: ug({nstates},{nstates},{natoms},3)""".format(
            natoms=natoms, nstates=nstates
        )
        call = "call dpem( x, 0, u, ug )"
        writes = "\n".join(
            "    write(*,'(A,1X,I0,1X,ES26.17E3)') "
            "'CHEMPOTPY_REF', {0}, u({1},{2})".format(
                (row - 1)*nstates + column, row, column
            )
            for row in range(1, nstates + 1)
            for column in range(1, nstates + 1)
        )
        coordinate_name = "x"
    elif entry_point == "dpem" and len(arguments) == 8:
        declarations = """    real(8) :: x({natoms},3), v({nstates})
    real(8) :: tg({nstates},{natoms},3)
    real(8) :: td({nstates},{nstates},{natoms},3)
    real(8) :: t({nstates},{nstates}), u({nstates},{nstates})
    real(8) :: ug({nstates},{nstates},{natoms},3)""".format(
            natoms=natoms, nstates=nstates
        )
        call = "call dpem( x, 0, v, tg, td, t, u, ug )"
        writes = "\n".join(
            "    write(*,'(A,1X,I0,1X,ES26.17E3)') "
            "'CHEMPOTPY_REF', {0}, u({1},{2})".format(
                (row - 1)*nstates + column, row, column
            )
            for row in range(1, nstates + 1)
            for column in range(1, nstates + 1)
        )
        coordinate_name = "x"
    elif entry_point == "pes" and len(arguments) == 8:
        natoms = 3
        declarations = """    real(8) :: xyz(10000,3), p({nstates})
    real(8) :: g({nstates},{natoms},3)
    real(8) :: d({nstates},{nstates},{natoms},3)""".format(
            natoms=natoms, nstates=nstates
        )
        call = "call pes( xyz, 1, 2, 3, 0, p, g, d )"
        writes = "\n".join(
            "    write(*,'(A,1X,I0,1X,ES26.17E3)') "
            "'CHEMPOTPY_REF', {0}, p({0})".format(index)
            for index in range(1, nstates + 1)
        )
        coordinate_name = "xyz"
    elif entry_point == "pes" and len(arguments) == 9:
        natoms = 3
        declarations = """    real(8) :: xyz({natoms},3), p({nstates})
    real(8) :: g({nstates},{natoms},3)
    real(8) :: d({nstates},{nstates},{natoms},3)""".format(
            natoms=natoms, nstates=nstates
        )
        call = "call pes( xyz, 1, 1, 1, 3, 0, p, g, d )"
        writes = "\n".join(
            "    write(*,'(A,1X,I0,1X,ES26.17E3)') "
            "'CHEMPOTPY_REF', {0}, p({0})".format(index)
            for index in range(1, nstates + 1)
        )
        coordinate_name = "xyz"
    else:
        raise ValueError("unsupported signature {}({}".format(
            entry_point, signature
        ))

    blocks = []
    for geometry_index in range(1, REGRESSION_GEOMETRY_COUNT+1):
        geometry_variant = (
            "torsion"
            if system_name == "C6H6O"
            else ""
        )
        blocks.append(
            "    {name} = 0.0d0\n{coordinates}\n    {call}\n{writes}".format(
                name=coordinate_name,
                coordinates=assignments(
                    natoms,
                    geometry_index,
                    coordinate_name,
                    geometry_variant,
                    system_name,
                ),
                call=call,
                writes=writes,
            )
        )
    path_assignment = ""
    if "path" in arguments:
        path_assignment = "    data_path = {!r}\n".format(
            str(data_path.resolve()) + os.sep
        )
    return """
program capture_library_reference
    implicit none
{declarations}
{path_assignment}{blocks}
end program capture_library_reference
""".format(
        declarations=declarations,
        path_assignment=path_assignment,
        blocks="\n".join(blocks),
    )


def compile_dependencies(source: Path, source_text: str) -> tuple[Path, ...]:
    """Return extra Fortran sources needed to link one historical surface."""

    support_sources = tuple(
        source.parent / support_name
        for support_name in SUPPORT_SOURCES.get(
            (source.parent.name, source.stem), ()
        )
    )
    dependencies = list(core_fortran_dependencies(
        source_text, support_sources
    ))
    if re.search(r"\bcall\s+dsyev\b", source_text, re.IGNORECASE):
        dependencies.append(INTERNAL_DSYEV)
    dependencies.extend(support_sources)
    return tuple(dependencies)


def capture_source(
    compiler: str,
    source: Path,
    work_root: Path,
    geometry_system_name: Optional[str] = None,
    runtime_checks: bool = False,
) -> CaptureResult:
    """Compile and run one source, returning a serializable reference record."""

    relative = source.relative_to(REPOSITORY_ROOT)
    key = "{}/{}".format(source.parent.name, source.stem)
    try:
        source_text = source.read_text(errors="replace")
        entry_point, signature = interface_signature(source_text)
        arguments = signature.split(",")
        if len(arguments) in {8, 9}:
            natoms = 3
            nstates = first_integer_parameter(
                source_text, "nstates", "state_count"
            )
        elif entry_point == "pes" and len(arguments) == 6 and arguments[2] != "path":
            natoms = 5
            nstates = first_integer_parameter(
                source_text, "nstates", "state_count"
            )
        else:
            natoms = first_integer_parameter(
                source_text, "natoms", "atom_count"
            )
            nstates = first_integer_parameter(
                source_text, "nstates", "state_count"
            )
        work_directory = work_root / source.parent.name / source.stem
        work_directory.mkdir(parents=True)
        driver = work_directory / "driver.f90"
        executable = work_directory / "capture"
        selected_geometry_system = (
            SURFACE_GEOMETRY_SYSTEMS.get(
                (source.parent.name, source.stem), source.parent.name
            )
            if geometry_system_name is None
            else geometry_system_name
        )
        driver.write_text(standard_driver(
            entry_point,
            signature,
            natoms,
            nstates,
            REPOSITORY_ROOT / "chempotpy",
            selected_geometry_system,
        ))
        form_flags = (
            ["-ffixed-form", "-ffixed-line-length-72"]
            if source.suffix.lower() == ".f"
            else ["-ffree-form", "-ffree-line-length-none"]
        )
        common_flags = [
            compiler,
            "-O0",
            "-fallow-argument-mismatch",
            "-std=legacy",
            "-J",
            str(work_directory),
            "-I",
            str(source.parent),
        ]
        if runtime_checks:
            common_flags.extend(RUNTIME_CHECK_FLAGS)
        objects = []
        compile_inputs = [
            (
                dependency,
                ["-ffixed-form", "-ffixed-line-length-72"]
                if dependency.suffix.lower() == ".f"
                else ["-ffree-form", "-ffree-line-length-none"],
            )
            for dependency in compile_dependencies(source, source_text)
        ]
        compile_inputs.extend(((source, form_flags), (driver, [
            "-ffree-form", "-ffree-line-length-none"
        ])))
        for index, (compile_source, compile_flags) in enumerate(compile_inputs):
            object_path = work_directory / "source_{}.o".format(index)
            compiled = subprocess.run(
                [
                    *common_flags,
                    *compile_flags,
                    "-c",
                    str(compile_source),
                    "-o",
                    str(object_path),
                ],
                cwd=work_directory,
                capture_output=True,
                text=True,
            )
            if compiled.returncode:
                raise RuntimeError(
                    "compile failed for {}:\n{}".format(
                        compile_source, compiled.stderr
                    )
                )
            objects.append(object_path)
        linked = subprocess.run(
            [compiler, *(str(path) for path in objects), "-o", str(executable)],
            cwd=work_directory,
            capture_output=True,
            text=True,
        )
        if linked.returncode:
            raise RuntimeError("link failed:\n{}".format(linked.stderr))
        completed = subprocess.run(
            [str(executable)],
            cwd=source.parent,
            capture_output=True,
            text=True,
            timeout=120 if runtime_checks else 30,
        )
        if completed.returncode:
            raise RuntimeError(
                "execution failed ({}):\n{}{}".format(
                    completed.returncode, completed.stdout, completed.stderr
                )
            )
        values = [
            line.split()[-1]
            for line in completed.stdout.splitlines()
            if line.startswith("CHEMPOTPY_REF ")
        ]
        expected_count = REGRESSION_GEOMETRY_COUNT*(
            nstates*nstates if entry_point == "dpem" else nstates
        )
        if len(values) != expected_count:
            raise RuntimeError(
                "captured {} of {} values; output:\n{}".format(
                    len(values), expected_count, completed.stdout
                )
            )
        return CaptureResult(
            key=key,
            record={
                "entry_point": entry_point,
                "source_sha256": hashlib.sha256(
                    source.read_bytes()
                ).hexdigest(),
                "natoms": natoms,
                "nstates": nstates,
                "signature": signature,
                "values": values,
            },
            error="",
        )
    except Exception as error:  # Report every surface in one batch.
        return CaptureResult(
            key=key,
            record=None,
            error="{}: {}".format(relative, error),
        )


def main() -> int:
    """Capture all requested sources and write one deterministic JSON fixture."""

    parser = argparse.ArgumentParser()
    parser.add_argument("sources", nargs="*", type=Path)
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--runtime-checks", action="store_true")
    args = parser.parse_args()
    if args.all and args.sources:
        parser.error("sources and --all are mutually exclusive")
    if not args.all and not args.sources:
        parser.error("provide sources or --all")
    if args.all:
        from chempotpy.core.registry import discover_surface_sources

        args.sources = [
            item.path for item in discover_surface_sources() if item.is_surface
        ]
    compiler = shutil.which("gfortran")
    if compiler is None:
        parser.error("gfortran is required")
    sources = tuple(sorted(path.resolve() for path in args.sources))
    with tempfile.TemporaryDirectory(prefix="chempotpy-library-reference-") as tmp:
        work_root = Path(tmp)
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=args.jobs
        ) as executor:
            results = list(executor.map(
                lambda source: capture_source(
                    compiler,
                    source,
                    work_root,
                    runtime_checks=args.runtime_checks,
                ),
                sources,
            ))
    failures = [result for result in results if result.error]
    for failure in failures:
        print("FAIL {}: {}".format(failure.key, failure.error))
    document = {
        "baseline_version": BASELINE_VERSION,
        "surfaces": {
            result.key: result.record
            for result in sorted(results, key=lambda item: item.key)
            if result.record is not None
        }
    }
    serialized = json.dumps(document, indent=2, sort_keys=True) + "\n"
    if args.output is None:
        print(serialized, end="")
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(serialized)
    print("captured: {}".format(len(results) - len(failures)))
    print("failed: {}".format(len(failures)))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
