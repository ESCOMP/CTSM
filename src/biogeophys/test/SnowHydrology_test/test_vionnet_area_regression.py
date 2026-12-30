"""Compile the unchanged production Vionnet call and kernel, then test area invariance.

The surrounding test driver supplies two snow layers; it is not a complete CTSM
case or pFUnit test. Production density, load accumulation and kernel expressions
are extracted verbatim. Parameters are those read in GC run 46922728977.
"""
from pathlib import Path
import re
import subprocess
import sys
import tempfile

source = Path(sys.argv[1]).read_text()

def extract(pattern):
    matches = re.findall(pattern, source, flags=re.M | re.S)
    if len(matches) != 1:
        raise RuntimeError(f"Expected one production block, got {len(matches)}: {pattern}")
    return matches[0]

kernel = extract(r"^  function OverburdenCompactionVionnet2012\([\s\S]*?^  end function OverburdenCompactionVionnet2012")
call = extract(r"^ +ddz2 = OverburdenCompactionVionnet2012\([\s\S]*?^ +bi = bi\)")
mass = extract(r"^ +wx = \(h2osoi_ice\(c,j\) \+ h2osoi_liq\(c,j\)\)$")
density = extract(r"^ +bi = h2osoi_ice\(c,j\) / \(frac_sno_fluxes\(c\) \* dz\(c,j\)\)$")
load = extract(r"^ +burden\(c\) = burden\(c\) \+ wx$")
program = """
module tested
  use iso_fortran_env, only: r8 => real64
  implicit none
  real(r8), parameter :: denh2o = 1000._r8
  type :: params_type
    real(r8) :: ceta = 358._r8
    real(r8) :: eta0_vionnet = 7622370._r8
  end type
  type(params_type) :: params_inst
contains
""" + kernel + """
  subroutine rates(f, liquid, thickness, ice_density, output)
    real(r8), intent(in) :: f, liquid(2), thickness(2), ice_density(2)
    real(r8), intent(out) :: output(2)
    real(r8) :: h2osoi_ice(1,2), h2osoi_liq(1,2), dz(1,2)
    real(r8) :: frac_sno_fluxes(1), burden(1), wx, bi, td, ddz2
    integer :: c, j
    c = 1
    frac_sno_fluxes(c) = f
    dz(c,:) = thickness
    h2osoi_ice(c,:) = f * ice_density * thickness
    h2osoi_liq(c,:) = f * liquid
    td = 2._r8
    burden(c) = 0._r8
    do j = 1, 2
""" + mass + "\n" + density + "\n" + call + """
      output(j) = ddz2
""" + load + """
    end do
  end subroutine rates
end module tested

program check
  use tested
  implicit none
  real(r8), parameter :: fractions(5) = [1._r8, .75_r8, .5_r8, .25_r8, .1_r8]
  real(r8), parameter :: thickness(2) = [.12_r8, .18_r8], ice_density(2) = [180._r8, 260._r8]
  real(r8) :: liquid(2), result(2), reference(2), expected, viscosity, mass, load
  integer :: wet, i, j, failures, controls
  failures = 0
  controls = 0
  do wet = 0, 1
    liquid = real(wet,r8) * [2.4_r8, 5.4_r8]
    call rates(1._r8, liquid, thickness, ice_density, reference)
    do i = 1, size(fractions)
      call rates(fractions(i), liquid, thickness, ice_density, result)
      load = 0._r8
      do j = 1, 2
        ! Independent oracle using the local snow geometry and water content.
        mass = ice_density(j)*thickness(j)+liquid(j)
        viscosity = (4._r8*7622370._r8*ice_density(j)/358._r8) &
             * exp(.1_r8*2._r8+.023_r8*ice_density(j)) &
             / (1._r8+60._r8*liquid(j)/(1000._r8*thickness(j)))
        expected = -(load+mass/2._r8)/viscosity
        if (abs(reference(j)-expected)>1.e-12_r8*abs(expected)) error stop 11
        if (i==1) controls=controls+1
        if (abs(result(j)-expected)>1.e-12_r8*abs(expected)) failures=failures+1
        write(*,'(a,i1,a,f5.2,a,i1,a,es15.7,a,es15.7)') &
             'wet=',wet,' fraction=',fractions(i),' layer=',j,' actual=',result(j),' expected=',expected
        load=load+mass
      end do
    end do
  end do
  print *, 'FULL_COVER_CONTROLS=',controls
  print *, 'AREA_INVARIANT_FAILURES=',failures
  if (failures /= 0) stop 42
end program check
"""
with tempfile.TemporaryDirectory() as tmp:
    f = Path(tmp) / "probe.f90"
    exe = Path(tmp) / "probe"
    f.write_text(program)
    subprocess.run(["gfortran", "-std=f2008", "-O0", "-fcheck=all",
                    "-ffpe-trap=invalid,zero,overflow", "-ffree-line-length-none",
                    str(f), "-o", str(exe)], cwd=tmp, check=True)
    result = subprocess.run([str(exe)], cwd=tmp)
    sys.exit(result.returncode)
