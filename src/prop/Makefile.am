AUTOMAKE_OPTIONS = subdir-objects
noinst_LTLIBRARIES = libbagel_prop.la
libbagel_prop_la_SOURCES = multipole.cc hyperfine.cc momentum.cc momentum_london.cc momentum_point.cc current.cc overlap_point.cc moprint.cc sphmultipole.cc \
						   aim_wfx_export.cc aim_h5_export.cc aim_direct_bridge.cc \
						   pseudospin/stevensop.cc pseudospin/pseudospin.cc
AM_CXXFLAGS=-I$(top_srcdir)
AIM_DIRECT_CFLAGS =
if AIM_DIRECT_BLAS
AIM_DIRECT_CFLAGS += -DAIM_HAVE_SYSTEM_BLAS_LAPACK=1 -DAIM_BLAS_LP64=1
endif
if AIM_DIRECT_MKL
AIM_DIRECT_CFLAGS += -DAIM_HAVE_MKL=1
endif
if AIM_DIRECT_MKL_BATCH
AIM_DIRECT_CFLAGS += -DAIM_HAVE_CBLAS_DGEMM_BATCH=1
endif
if AIM_DIRECT
libbagel_prop_la_SOURCES += aim_direct/aim.c
AM_CFLAGS=-std=c17 -ffp-contract=off -D_POSIX_C_SOURCE=200809L -I$(top_srcdir)/src/prop/aim_direct $(AIM_DIRECT_CFLAGS)
if HAVE_AIM_H5
AM_CFLAGS+=-DAIM_HAVE_HDF5
endif
endif

