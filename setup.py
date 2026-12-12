from setuptools import setup, find_packages
from pathlib import Path

# see https://packaging.python.org/guides/single-sourcing-package-version/
version_dict = {}
with open(Path(__file__).parents[0] / "chempeslib/_version.py") as fp:
    exec(fp.read(), version_dict)
version = version_dict["__version__"]
del version_dict

setup(
    name="chempeslib",
    version=version,
    author=(
        "Yinan Shu, Zoltan Varga, Dayou Zhang, Donald G. Truhlar, "
        "Ruben Meana-Paneda"
    ),
    description=(
        "ChemPESLib: a self-contained Python and modern Fortran library of "
        "potential energy surfaces and diabatic potential energy matrices"
    ),
    long_description=(Path(__file__).parent / "README.md").read_text(),
    long_description_content_type="text/markdown",
    url="https://github.com/rmeanapa/chempeslib",
    project_urls={
        "Documentation": "https://github.com/rmeanapa/chempeslib#readme",
        "Source": "https://github.com/rmeanapa/chempeslib",
        "Submit a PES": (
            "https://github.com/rmeanapa/chempeslib/issues/new"
            "?template=new-pes.yml"
        ),
        "Issues": "https://github.com/rmeanapa/chempeslib/issues",
    },
    license=(
        "GPL-3.0-or-later for original project contributions covered by the "
        "GPL grant. Inherited code, surfaces and data retain their applicable "
        "terms. See NOTICE and the accompanying license files."
    ),
    python_requires=">=3.8",
    packages=find_packages(exclude=("tests", "tests.*")),
    package_data={
        "chempeslib": ["*/*.f90", "*/*.license", "core/*.json"],
    },
    exclude_package_data={
        "chempeslib": [
            "C3H7NO/chempeslib_c3h7no_nma_deltapip_2021_fit.f90",
            "C2H6O/chempeslib_c2h6o_ethanol_deltapip_2022_fit.f90",
            "H2O2/chempeslib_h2o2_apty_2016_fit.f90",
            "LiH2p/chempeslib_lih2p_1_1ap_2023_fit.f90",
            "LiH2p/chempeslib_lih2p_2_1ap_2023_fit.f90",
            "LiH2p/chempeslib_lih2p_1_1app_2023_fit.f90",
            "LiH2p/chempeslib_lih2p_1_3ap_2023_fit.f90",
            "LiH2p/chempeslib_lih2p_2_3ap_2023_fit.f90",
            "LiH2p/chempeslib_lih2p_1_3app_2023_fit.f90",
            "AsH3/chempeslib_ash3_avqz_dk_2019_fit.f90",
            "AsH3/chempeslib_ash3_vqz_pp_f12_2019_fit.f90",
            "AsH3/chempeslib_ash3_cyt18_2019_fit.f90",
            "PH3/chempeslib_ph3_salty_2015_fit.f90",
            "core/chempeslib_xy3_morbid_basis.f90",
            "NH3/chempeslib_nh3_byte_2011_fit.f90",
            "NH3/chempeslib_nh3_coyute_2019_fit.f90",
            "H3Op/chempeslib_h3op_exel_2020_fit.f90",
            "HC2O4m/chempeslib_hc2o4m_pip_2026_fit.f90",
            "CH5p/chempeslib_ch5p_qu_pip_2024_fit.f90",
            "N2Op/chempeslib_n2op_quartet_fit.f90",
            "CNH/chempeslib_cnh_makhnev_parameters.f90",
            "LiFH/chempeslib_lifh_ap_parameters.f90",
            "FHFm/chempeslib_fhfm_cm_fit.f90",
            "Na2Rb2/chempeslib_na2rb2_liu_fit.f90",
            "HeH2p/chempeslib_heh2p_adt_grid.f90",
            "ClH2/chempeslib_clh2_abc_parameters.f90",
            "FH2/chempeslib_fh2_abc_parameters.f90",
            "FNH3/chempeslib_fnh3_finn_parameters.f90",
        ],
    },
    install_requires=[
        'numpy',
    ],
    entry_points={
        "console_scripts": [
            "chempeslib-provider=chempeslib.core.python.provider_cli:main",
            "chempeslib-socket-client=chempeslib.core.python.socket_client_cli:main",
        ],
    },
    zip_safe=False,
)
