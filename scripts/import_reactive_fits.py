"""Translate the pinned FHF-, N2O+, and Na2Rb2 author releases at build time."""
import io
import re
import tarfile
import textwrap
import zipfile
import zlib

import numpy as np

from scripts.format_fortran import format_source_text, normalize_procedures, remove_terminal_returns


def module(name, entry, constants, procedures):
    source = (f"! Generated from the authors' release; see the adjacent surface license.\nmodule {name}\n"
            "    use chempeslib_kinds, only: wp\n"
            "    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value\n"
            f"    implicit none\n    private\n    public :: {entry}\n{constants}\n    contains\n\n"
            f"{procedures}\nend module {name}\n")
    source = normalize_procedures(source)
    source = "\n".join(remove_terminal_returns(source.splitlines())) + "\n"
    return format_source_text(source)



def array(name, values):
    numbers = [format(v, ".17e") + "_wp" for v in values]
    rows = textwrap.wrap(", ".join(numbers), 100, break_long_words=False, break_on_hyphens=False)
    return (f"    real(wp), parameter :: {name}(*) = [ &\n"
            + " &\n".join("        " + row for row in rows) + " ]\n")


def fixed_statements(text):
    statements = []
    for raw in text.splitlines():
        if not raw or raw[0].lower() in "c*!" or not raw.strip() or raw.lstrip().startswith("!"):
            continue
        code = raw.split("!")[0].rstrip()
        if len(code) <= 6:
            continue
        if code[5] not in " 0":
            statements[-1] += code[6:].strip().lower()
        else:
            statements.append((code[:5].strip() + " " + code[6:].strip()).strip().lower())
    return statements


def fhf(pdf):
    lines = []
    for stream in re.findall(rb"stream\r?\n(.*?)\r?\n?endstream", pdf, re.S):
        try:
            page = zlib.decompress(stream)
        except zlib.error:
            continue
        rows = {}
        for baseline, literal in re.findall(rb"[-.\d]+ ([-.\d]+)\s+Tm\s+/TT1\s+1\s+Tf\s+\(((?:\\.|[^()\\])*)\)\s*Tj", page):
            rows.setdefault(baseline, []).append(re.sub(rb"\\([()\\])", rb"\1", literal).decode("latin1"))
        lines.extend("".join(parts).rstrip() for parts in rows.values())
    routines = "\n".join(fixed_statements("\n".join(lines))).split("\nend\n")
    procedures = []
    for routine in routines:
        if not routine.strip():
            continue
        lines = routine.splitlines()
        header = lines.pop(0).replace("real*8", "real(wp)")
        args = header[header.index("(" ,header.index("function") if "function" in header else 0)+1:-1].split(",")
        shape = {}
        for line in lines:
            if line.startswith("dimension "):
                shape.update(re.findall(r"(\w+)\(([^)]+)\)", line))
        body = [l for l in lines if not l.startswith(("implicit ", "dimension ")) and l not in ("return", "end")]
        words = set(re.findall(r"\b[a-z]\w*\b"," ".join(body+args)))
        words -= set("acos call cos do else endif enddo eq exp ff fhfm ge if le sin sp sqrt swhf swff tanh th then v2b".split())
        words.update(args)
        if "function" in header:
            words.discard(re.search(r"function (\w+)",header)[1])
        variables = sorted(words-{"i"})
        declarations = textwrap.wrap(", ".join(v+"("+shape[v]+")" if v in shape else v for v in variables), 95)
        declarations = " &\n            ".join(declarations)
        procedures.append("    !> @brief Evaluate a term of the Cornaton–Marquardt bifluoride fit.\n    "+header
                          +"\n        real(wp) :: "+declarations+"\n"+("        integer :: i\n" if "i" in words else "")
                          +"\n".join("        "+l for l in body)+"\n    end "+("function" if "function" in header else "subroutine"))
    return module("chempeslib_fhfm_cm_fit", "fhfm", "", "\n\n".join(procedures))


def n2op(archive):
    constants = ""; procedures = []
    with zipfile.ZipFile(archive) as source:
        for key, n, inputs in [("noplus", 6, 1), ("n2", 6, 1), ("n2o", 15, 3)]:
            weights, biases = [np.loadtxt(io.BytesIO(source.read(key+"_"+suffix+".txt"))).ravel()
                               for suffix in ("weights", "biases")]
            assert weights.size == inputs*n+n*n+n and biases.size == 2*n+1
            constants += array("weights_"+key, weights) + array("biases_"+key, biases)
            procedures.append(f"""    !> @brief Evaluate the published {key} tanh network.
    pure function network_{key}( q ) result(energy)
        real(wp), intent(in) :: q({inputs})
        real(wp) :: energy, a({n}), b({n})
        integer  :: i
        do i = 1, {n}
            a(i) = tanh(dot_product(weights_{key}((i-1)*{inputs}+1:i*{inputs}),q)+biases_{key}(i))
        enddo
        do i = 1, {n}
            b(i) = tanh(dot_product(weights_{key}({inputs*n}+(i-1)*{n}+1:{inputs*n}+i*{n}),a)+biases_{key}({n}+i))
        enddo
        energy = dot_product(weights_{key}({inputs*n+n*n+1}:),b)+biases_{key}({2*n+1})
    end function network_{key}""")
    procedures.append("""    !> @brief Combine the three-body PIP network with the two diatomic asymptotes in hartree.
    pure function energy_at( q ) result(energy)
        real(wp), intent(in) :: q(3,3)
        real(wp) :: r(3), y(3), energy, switch(3)
        ! Preserve the original binary32 literals used when the published network was trained.
        r = real(0.5291772083,wp)*[norm2(q(1,:)-q(2,:)),norm2(q(1,:)-q(3,:)),norm2(q(2,:)-q(3,:))]
        y = exp(-real(0.8,wp)*r)
        switch = 1.0_wp-0.5_wp*(1.0_wp+tanh(r-real(4.3,wp))/real(0.95,wp))
        energy = (network_n2o([(y(1)+y(2))/2,y(1)*y(2),y(3)])*product(switch) + &
            network_noplus(r(1:1))+network_noplus(r(2:2))+network_n2(r(3:3)))*real(0.03674931,wp)
    end function energy_at""")
    return module("chempeslib_n2op_quartet_fit", "energy_at", constants, "\n\n".join(procedures))


def working_precision(statement):
    """Preserve the release's double literals and math at the library working kind."""
    def literal(match):
        mantissa, exponent = match.groups()
        if int(exponent):
            return f"{mantissa}e{exponent}_wp"
        if "." not in mantissa:
            mantissa += ".0"
        return mantissa + "_wp"

    statement = re.sub(r"(?<!\w)(\d+\.?\d*|\.\d+)d([+-]?\d+)", literal, statement)
    statement = re.sub(r"\bd(abs|acos|cos|exp|sin|sqrt)\(", r"\1(", statement)
    return statement


def narb(archive):
    with zipfile.ZipFile(archive) as outer, tarfile.open(fileobj=io.BytesIO(outer.read("PES-Program.tar"))) as source:
        files = {m.name: source.extractfile(m).read().decode("latin1") for m in source.getmembers() if m.isfile()}
    constants = ""; procedures = []
    for key in "abc":
        values = np.array([float(v) for v in files[f"W{key}.txt"].lower().split("tansig")[0].split()])
        assert len(values) == 4317, len(values)
        # Split to keep each Fortran statement within the continuation limit.
        chunks = [f"w{key}{i}" for i in range(0,len(values),400)]
        for i, label in zip(range(0,len(values),400),chunks):
            constants += array(label, values[i:i+400])
        constants += f"    real(wp), parameter :: w{key}(*) = [ &\n        "+", ".join(chunks)+" ]\n"
    for key in ("na2","rb2","narb"):
        xy = np.loadtxt(io.StringIO(files[key+"_ab_con.txt"]))
        constants += array("x_"+key, xy[:,0])+array("y_"+key,xy[:,1])
        procedures.append(f"""    !> @brief Interpolate the published {key} dimer potential.
    function v_{key}( r ) result(energy)
        use chempeslib_interpolation, only: cubic_spline_coefficients, evaluate_cubic_spline
        real(wp), intent(in) :: r
        real(wp) :: energy, second(size(x_{key}))
        call cubic_spline_coefficients(x_{key},y_{key},1.e30_wp,1.e30_wp,second)
        call evaluate_cubic_spline(x_{key},y_{key},second,r,energy)
    end function v_{key}""")
    procedures.append("""    !> @brief Apply the 32–50–50–1 network and restore the published wavenumber scale.
    function network( x, w ) result(value)
        real(wp), intent(in) :: x(32), w(4317)
        real(wp) :: value, a(50), b(50), features(32), ranges(2,32)
        ranges = reshape(w(4252:4315),[2,32])
        features = 2*(x-ranges(1,:))/(ranges(2,:)-ranges(1,:))-1
        a = tanh(matmul(features,reshape(w(1:1600),[32,50]))+w(1601:1650))
        b = tanh(matmul(a,reshape(w(1651:4150),[50,50]))+w(4151:4200))
        value = (w(4317)-w(4316))*(dot_product(w(4201:4250),b)+w(4251)+1)/2+w(4316)
    end function network""")
    sr=fixed_statements(files["1-sr_nnpes.F90"])
    sr=sr[:sr.index("subroutine nnfit_1(ndim,ntot,r0,vx)")]+sr[sr.index("subroutine bemsav(x,p)"):]
    for i,key in enumerate("abc",1):
        sr=[f"v{key}(1) = network(txinput,w{key})" if l.startswith(f"call nnfit_{i}(") else l for l in sr]
    coords=fixed_statements(files["coordinate.f"])
    segments=[sr, *[fixed_statements(files[f]) for f in ("2-narbnarb_lrpes.f","3-na2rb2_lrpes.f")],
              coords[coords.index("subroutine ctstojcb(mass,ctsq,jcbq)"):coords.index("subroutine change_atoms_order_q(q1,q2)")],
              fixed_statements(files["pes_interface.f"])]
    # Separate the last dispersion term at an additive boundary in both asymptotes.
    # The legacy continuation lines form one expression longer than 132 columns.
    for segment in segments:
        lines=[]
        for l in segment:
            if l == "integer i,j" and segment is sr:
                continue
            l = l.replace("u_el,u_ind,u_disp,vdd,vdq,vqq,vdo", "u_el,u_ind,u_disp")
            if l == "real*8 u_dd,u_dq1,u_dq2,u_qq":
                l = "real*8 u_qq"
            if l.startswith("term(1)=-1.5d0") and len(l) > 115:
                l = l.replace("+1.5d0*gaa*gab", " &\n            +1.5d0*gaa*gab")
            if l == "cosine=q1q2/(absq1*absq2)":
                l = "cosine=1.0_wp"
            if l == "if(absq1.le.1.d-8.or.absq2.le.1.d-8) then":
                l = "if(absq1>1.e-8_wp.and.absq2>1.e-8_wp)then"
            if l == "cosine=1.d0":
                l = "cosine=max(-1.0_wp,min(1.0_wp,q1q2/(absq1*absq2)))"
            if "external" in l or l.startswith("include "):
                continue
            if l.startswith("function "): current=l.split("(")[0].split()[1]
            if " stop " in l:
                l=l.split(" stop ")[0]+f" then\n            {current} = ieee_value(0.0_wp,ieee_quiet_nan)\n            return\n        endif"
            if l.startswith("stop "): l="vtot = ieee_value(0.0_wp,ieee_quiet_nan)"
            if l.startswith("data mass"): continue
            if l=="real*8 :: mass1(4),mass2(4)":
                l="real(wp), parameter :: mass1(4) = [23,87,23,87], mass2(4) = [23,23,87,87]"
            if "goto 1010" in l:
                l=l.replace("goto 1010","then\n            vpes = vcut\n            return\n        endif")
            if l.startswith("1010 "): continue
            l=l.replace("real*8","real(wp)").replace("double precision","real(wp)")
            l = re.sub(r"^(real\(wp\)|integer)\s+(?!::)(?=\w)", r"\1 :: ", l)
            if re.match(r"(function|subroutine) ",l):
                lines.append("\n    !> @brief Evaluate the "+l.split("(")[0].split()[1]+" part of the sodium-rubidium fit.")
            lines.append("        "+working_precision(l))
        procedures.append("\n".join(lines))
    return module("chempeslib_na2rb2_liu_fit","pes_interface",constants,"\n\n".join(procedures))
