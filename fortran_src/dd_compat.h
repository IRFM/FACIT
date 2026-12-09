! dd_compat.h -- Data Dictionary compatibility macros for FACIT (DD 3.42.x and DD 4.x)
!
! Follows the ITER IMAS compatibility pattern used in PION (fortran_imas/dd_compat.h)
! and TORBEAM (src/libsrc/dd_compat.h).
!
! DD_MAJOR and DD_MINOR are passed by the build system (-DDD_MAJOR=... -DDD_MINOR=...),
! derived from `pkg-config --modversion al-fortran` or IMAS_VERSION.
! Without DD_MAJOR, DD 4.x names are used.
!
! Key differences handled between DD 3.x and DD 4.x for FACIT
! (equilibrium, core_profiles -> core_transport):
!   - equilibrium/.../magnetic_axis/b_field_phi    (DD >= 3.42; DD < 3.42: b_field_tor)
!   - equilibrium/.../global_quantities/psi_magnetic_axis (DD >= 4; DD 3.x: psi_axis)
!   - core_profiles/core_transport .../ion/name    (DD >= 3.42; DD < 3.42: label)
!   - .../ion/element/z_n                          (DD >= 4: INT_0D; DD 3.x: FLT_0D)
!   - core_transport/model/profiles_1d/grid_v      (DD >= 4: dedicated grid_v)
!   - poloidal flux COCOS sign convention          (DD >= 4: COCOS 17; DD 3.x: COCOS 11)

#ifndef FACIT_DD_COMPAT_H
#define FACIT_DD_COMPAT_H

#ifndef DD_MAJOR
#define DD_MAJOR 4
#endif
#ifndef DD_MINOR
#define DD_MINOR 0
#endif

#if DD_MAJOR >= 4 || (DD_MAJOR == 3 && DD_MINOR >= 42)
#define DD_B_FIELD_PHI       b_field_phi
#define DD_ION_NAME          name
#else
#define DD_B_FIELD_PHI       b_field_tor
#define DD_ION_NAME          label
#endif

#if DD_MAJOR >= 4
#define DD_PSI_MAGNETIC_AXIS psi_magnetic_axis
#define DD_Z_N(x)            nint(x)
#define DD_Z_N_INVALID       ids_int_invalid
#define DD_HAS_GRID_V        1
#define DD_COCOS             17
#else
#define DD_PSI_MAGNETIC_AXIS psi_axis
#define DD_Z_N(x)            (x)
#define DD_Z_N_INVALID       ids_real_invalid
#define DD_HAS_GRID_V        0
#define DD_COCOS             11
#endif

#endif
