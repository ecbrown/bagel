#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ(2.69)
AC_INIT([BAGEL], 1.2.0, [info@qsimulate.com], [], [http://www.nubakery.org])
AM_INIT_AUTOMAKE
AM_PATH_PYTHON
AC_CONFIG_SRCDIR([src/main.cc])
AC_CONFIG_HEADERS([bagel_config.h])
# since pyconfig.h sometimes needs to be compiled by the C compiler
AC_LANG([C])

AC_PREFIX_DEFAULT(["/usr/local/bagel"])

m4_include([m4/acx_mpi.m4])

AC_PROG_CC([gcc])
AC_PROG_CXX([g++])

AC_ARG_WITH(mpi, [AS_HELP_STRING([--with-mpi],[Use MPI. Please make sure mpicxx and mpif90 are in $PATH])], [with_mpi=$withval], [with_mpi=no])
if test x${with_mpi} = xopenmpi ; then
    echo "..openmpi requested.."
elif test x${with_mpi} = xintel ; then
    echo "..Intel mpi requested.."
elif test x${with_mpi} = xmvapich ; then
    echo "..mvapich requested.."
elif test x${with_mpi} != xno ; then
    AC_MSG_ERROR("Please specify MPI implementation (openmpi, intel, mvapich)")
fi
if test x${with_mpi} != xno; then
    ACX_MPI
    AC_PROG_CC([$MPICC])
    AC_PROG_CXX([$MPICXX])
    LIBS="${MPILIBS} ${LIBS}"
    CXXFLAGS="${CXXFLAGS}"
fi
AX_CXX_COMPILE_STDCXX_11([noext])

LT_INIT([disable-static])
AC_CONFIG_MACRO_DIR([m4])

AC_ARG_WITH([include], [AS_HELP_STRING([--with-include],[include flags])], [with_include=$withval], [with_include=no])
if test "x${with_include}" != xno; then
    CFLAGS="${with_include} ${CFLAGS}"
    CXXFLAGS="${with_include} ${CXXFLAGS}"
    CPPFLAGS="${with_include} ${CPPFLAGS}"
fi

AC_ARG_WITH([slater], [AS_HELP_STRING([--with-slater],[build F12 methods])], [slater=yes], [slater=no])
AC_ARG_WITH([libxc], [AS_HELP_STRING([--with-libxc],[build DFT with libxc])], [libxc=yes], [libxc=no])

#lapack and blas
AC_ARG_ENABLE(mkl, [AS_HELP_STRING([--enable-mkl],[enable MKL extensions.])], [use_mkl=$enable_mkl], [use_mkl=no])
AC_ARG_ENABLE(scalapack, [AS_HELP_STRING([--disable-scalapack],[disable scalapack.])], [use_scalapack=$enable_scalapack], [use_scalapack=yes])

if test "x${use_scalapack}" = xyes; then
    if test "x${with_mpi}" != xno; then
        AH_TEMPLATE([HAVE_SCALAPACK], [a scalapack library will be linked.])
        if test "x${use_mkl}" = xno; then
            AC_CHECK_LIB(scalapack, main,  [AC_DEFINE([HAVE_SCALAPACK]) LIBS="-lscalapack $LIBS"], [AC_MSG_ERROR("Linking against scalapack library failed.")])
        fi
    fi
fi

AX_BOOST_BASE([1.53], [], [AC_MSG_ERROR("BOOST version >= 1.53.0 required.")])
AX_BOOST_REGEX
AX_BOOST_UNIT_TEST_FRAMEWORK
AX_BOOST_SERIALIZATION
CPPFLAGS="${CPPFLAGS} ${BOOST_CPPFLAGS}"
LDFLAGS="${BOOST_LDFLAGS} ${LDFLAGS}"
LIBS="${BOOST_REGEX_LIB} ${BOOST_UNIT_TEST_FRAMEWORK_LIB} ${BOOST_SERIALIZATION_LIB} ${LIBS}"

AC_LANG_PUSH([C++])

# srootlist.h need to be compiled with C++11
if test "x${slater}" = xyes; then
  AC_CHECK_HEADERS([srootlist.h], [], [AC_MSG_ERROR(["srootlist.h not found"])], [])
  AC_CHECK_LIB(slater, main, , AC_MSG_ERROR(["libslater not found"]))
fi

if test "x${libxc}" = xyes; then
  AC_CHECK_HEADERS([xc.h], [], [AC_MSG_ERROR([xc.h not found or not working])], [])
  AC_CHECK_LIB(xc, main, , AC_MSG_ERROR([libxc not found]))
fi

#toggle for smith
AC_ARG_ENABLE(smith, [AS_HELP_STRING([--disable-smith],[disable SMITH code.])], [compile_smith=$enable_smith], [compile_smith=yes])
if test "x${compile_smith}" != xno; then
  if test "x${with_mpi}" = xno; then
    AC_MSG_ERROR("SMITH requires MPI")
  fi
  AC_DEFINE([COMPILE_SMITH], [], [Compile SMITH generated code])
fi

# optional canonical AIM HDF5 V110 exporter (--with-aim-h5=yes|no|auto)
AC_ARG_WITH(aim-h5, [AS_HELP_STRING([--with-aim-h5], [enable canonical 14-group AIM HDF5 V110 exporter (default: auto)])], [with_aim_h5=$withval], [with_aim_h5=auto])
have_aim_h5=no
if test "x${with_aim_h5}" != xno; then
  AC_CHECK_HEADER([hdf5.h], [
    AC_CHECK_LIB([hdf5], [H5Fcreate], [
      have_aim_h5=yes
      LIBS="-lhdf5 $LIBS"
      AC_DEFINE([HAVE_AIM_H5], [1], [Define if HDF5 AIM exporter is enabled])
    ], [
      if test "x${with_aim_h5}" = xyes; then
        AC_MSG_ERROR([--with-aim-h5 requested but -lhdf5 not found])
      fi
    ])
  ], [
    if test "x${with_aim_h5}" = xyes; then
      AC_MSG_ERROR([--with-aim-h5 requested but hdf5.h not found])
    fi
  ])
fi
AM_CONDITIONAL([HAVE_AIM_H5], [test "x${have_aim_h5}" = xyes])

# optional direct libaim 0.0.1 C17 bridge (OFF by default)
AC_ARG_ENABLE(aim-direct, [AS_HELP_STRING([--enable-aim-direct], [enable optional direct libaim 0.0.1 C17 bridge (default: no / OFF)])], [enable_aim_direct=$enableval], [enable_aim_direct=no])
if test "x${enable_aim_direct}" = xyes; then
  AC_DEFINE([BAGEL_AIM_DIRECT], [1], [Define if direct libaim C17 bridge is enabled])
fi
AM_CONDITIONAL([AIM_DIRECT], [test "x${enable_aim_direct}" = xyes])

AC_LANG_POP()

if test "x${use_mkl}" = xyes; then
    AC_CHECK_HEADERS([mkl.h], [], [AC_MSG_ERROR([mkl.h not found or not working])], [])
    AC_CHECK_LIB([mkl_intel_lp64], main, LIBS="-lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm $LIBS",
        AC_MSG_ERROR([Cannot find Intel Math Kernel Library]), [-lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm])

    if test "x${use_scalapack}" = xyes; then
        if test "x${with_mpi}" = xopenmpi; then
            AC_CHECK_LIB([mkl_scalapack_lp64], main, AC_DEFINE([HAVE_SCALAPACK]) LIBS="-lmkl_scalapack_lp64 -lmkl_blacs_openmpi_lp64 $LIBS",
                [AC_CHECK_LIB(scalapack, main,  [AC_DEFINE([HAVE_SCALAPACK]) LIBS="-lscalapack $LIBS"], [AC_MSG_ERROR("Linking against scalapack library failed.")])],
                [-lmkl_scalapack_lp64 -lmkl_blacs_openmpi_lp64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm])
        elif test "x${with_mpi}" != xno; then
            AC_CHECK_LIB([mkl_scalapack_lp64], main, AC_DEFINE([HAVE_SCALAPACK]) LIBS="-lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 $LIBS",
                [AC_CHECK_LIB(scalapack, main,  [AC_DEFINE([HAVE_SCALAPACK]) LIBS="-lscalapack $LIBS"], [AC_MSG_ERROR("Linking against scalapack library failed.")])],
                [-lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm])
        fi
    fi
fi

# The direct hosted AIM amalgamation uses BAGEL's configured BLAS/LAPACK
# provider. BAGEL's own Fortran bridge uses the LP64 integer interface; select
# oneMKL's matching LP64 libraries above, or use the provider already present
# in LIBS. Do not silently build a hosted AIM copy against an unrelated or
# guessed provider.
have_aim_direct_blas=no
have_aim_direct_mkl=no
have_aim_direct_mkl_batch=no
if test "x${enable_aim_direct}" = xyes; then
    AC_MSG_CHECKING([whether BAGEL's configured libraries provide BLAS and LAPACK for direct AIM])
    AC_LINK_IFELSE([AC_LANG_PROGRAM([[
        extern void dgemm_(const char *, const char *, const int *, const int *, const int *,
                          const double *, const double *, const int *, const double *, const int *,
                          const double *, double *, const int *);
        extern void dsyev_(const char *, const char *, const int *, double *, const int *, double *,
                           double *, const int *, int *);
        extern double ddot_(const int *, const double *, const int *, const double *, const int *);
    ]], [[
        const char no_trans = 'N', upper = 'U';
        const int one = 1;
        double a = 2.0, b = 3.0, c = 0.0, alpha = 1.0, beta = 0.0;
        double eigenvalue = 0.0, work = 0.0;
        int info = 0;
        dgemm_(&no_trans, &no_trans, &one, &one, &one, &alpha, &a, &one, &b, &one, &beta, &c, &one);
        dsyev_(&no_trans, &upper, &one, &a, &one, &eigenvalue, &work, &one, &info);
        return ddot_(&one, &a, &one, &b, &one) == 0.0;
    ]])], [have_aim_direct_blas=yes], [have_aim_direct_blas=no])
    AC_MSG_RESULT([${have_aim_direct_blas}])
    if test "x${have_aim_direct_blas}" != xyes; then
        AC_MSG_ERROR([--enable-aim-direct requires BAGEL's existing LIBS to provide dgemm_, dsyev_, and ddot_; use --enable-mkl or pass BAGEL's BLAS/LAPACK link flags in LIBS])
    fi

    if test "x${use_mkl}" = xyes; then
        have_aim_direct_mkl=yes
        AC_MSG_CHECKING([whether BAGEL's LP64 oneMKL provides ABI-matched CBLAS batch GEMM])
        AC_LINK_IFELSE([AC_LANG_PROGRAM([[
            #include <limits.h>
            #include <stdint.h>
            #include <mkl.h>
            #include <mkl_cblas.h>
            _Static_assert(sizeof(MKL_INT) * CHAR_BIT == 32,
                           "BAGEL uses the LP64 oneMKL integer interface");
        ]], [[
            CBLAS_TRANSPOSE trans[1] = { CblasNoTrans };
            MKL_INT dim[1] = { 1 }, leading[1] = { 1 }, groups[1] = { 1 };
            double alpha[1] = { 1.0 }, beta[1] = { 0.0 };
            double av[1] = { 2.0 }, bv[1] = { 3.0 }, cv[1] = { 0.0 };
            const double *a[1] = { av }, *b[1] = { bv };
            double *c[1] = { cv };
            cblas_dgemm_batch(CblasRowMajor, trans, trans, dim, dim, dim, alpha,
                              a, leading, b, leading, beta, c, leading, 1, groups);
            return cv[0] == 0.0;
        ]])], [have_aim_direct_mkl_batch=yes], [have_aim_direct_mkl_batch=no])
        AC_MSG_RESULT([${have_aim_direct_mkl_batch}])
    fi
fi
AM_CONDITIONAL([AIM_DIRECT_BLAS], [test "x${have_aim_direct_blas}" = xyes])
AM_CONDITIONAL([AIM_DIRECT_MKL], [test "x${have_aim_direct_mkl}" = xyes])
AM_CONDITIONAL([AIM_DIRECT_MKL_BATCH], [test "x${have_aim_direct_mkl_batch}" = xyes])

# ZGEMM3M is provided by MKL, OpenBLAS and perhaps others.
AC_CHECK_FUNC([zgemm3m_], [AC_DEFINE([HAVE_ZGEMM3M], [1], [Define if zgemm3m_ is present in BLAS .])])

if test "x${with_mpi}" != xno; then
    AC_CHECK_HEADERS([mpi.h], [], [AC_MSG_ERROR([mpi.h not found or not working])], [])
fi

AC_CONFIG_FILES([Makefile
                 src/Makefile
                 src/util/Makefile
                 src/util/input/Makefile
                 src/util/io/Makefile
                 src/util/parallel/Makefile
                 src/util/math/Makefile
                 src/asd/multisite/Makefile
                 src/asd/dimer/Makefile
                 src/asd/dmrg/Makefile
                 src/asd/orbital/Makefile
                 src/asd/Makefile
                 src/wfn/Makefile
                 src/grad/Makefile
                 src/integral/Makefile
                 src/scf/Makefile
                 src/df/Makefile
                 src/prop/Makefile
                 src/smith/Makefile
                 src/molecule/Makefile
                 src/pt2/Makefile
                 src/ci/Makefile
                 src/ci/ciutil/Makefile
                 src/ci/fci/Makefile
                 src/ci/zfci/Makefile
                 src/ci/ras/Makefile
                 src/response/Makefile
                 src/multi/Makefile
                 src/multi/casscf/Makefile
                 src/multi/zcasscf/Makefile
                 src/mat1e/Makefile
                 src/opt/Makefile
                 src/basis/Makefile])
AC_OUTPUT
