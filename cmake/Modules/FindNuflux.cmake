# - Try to find Nuflux (and its own cfitsio/photospline dependencies, which
#   nuflux/Fluxes.h transitively requires on the include path even for
#   consumers that never name a SplineFlux type directly).
# Defines:
#
#  NUFLUX_FOUND
#  NUFLUX_INCLUDE_DIR
#  NUFLUX_LIBRARY
#
# Search root: NUFLUX_ROOT_DIR / NUFLUX_DIR / $ENV{NUFLUX_ROOT_DIR} /
# $ENV{NUFLUX_DIR} -- expected to also contain the photospline and cfitsio
# installs (e.g. a single local prefix all three were installed into).

if (NUFLUX_ROOT_DIR OR NUFLUX_DIR OR (DEFINED ENV{NUFLUX_ROOT_DIR}) OR (DEFINED ENV{NUFLUX_DIR}) )
  set(NUFLUX_SEARCH_DIRS "" CACHE STRING "" FORCE)
  if (NUFLUX_ROOT_DIR)
    list (APPEND NUFLUX_SEARCH_DIRS "${NUFLUX_ROOT_DIR}" )
  endif()
  if (NUFLUX_DIR)
    list (APPEND NUFLUX_SEARCH_DIRS "${NUFLUX_DIR}" )
  endif()
  if (DEFINED ENV{NUFLUX_ROOT_DIR})
    list (APPEND NUFLUX_SEARCH_DIRS "$ENV{NUFLUX_ROOT_DIR}" )
  endif()
  if (DEFINED ENV{NUFLUX_DIR})
    list (APPEND NUFLUX_SEARCH_DIRS "$ENV{NUFLUX_DIR}" )
  endif()
endif()

if (NUFLUX_SEARCH_DIRS)
  find_path(NUFLUX_INCLUDE_DIR nuflux/nuflux.h PATHS ${NUFLUX_SEARCH_DIRS} PATH_SUFFIXES include NO_DEFAULT_PATH)
  find_library(NUFLUX_LIBRARY NAMES nuflux PATHS ${NUFLUX_SEARCH_DIRS} PATH_SUFFIXES lib lib64 NO_DEFAULT_PATH)
  find_path(PHOTOSPLINE_INCLUDE_DIR photospline/splinetable.h PATHS ${NUFLUX_SEARCH_DIRS} PATH_SUFFIXES include NO_DEFAULT_PATH)
  find_library(PHOTOSPLINE_LIBRARY NAMES photospline PATHS ${NUFLUX_SEARCH_DIRS} PATH_SUFFIXES lib lib64 NO_DEFAULT_PATH)
  find_path(NUFLUX_CFITSIO_INCLUDE_DIR fitsio.h PATHS ${NUFLUX_SEARCH_DIRS} PATH_SUFFIXES include NO_DEFAULT_PATH)
  find_library(NUFLUX_CFITSIO_LIBRARY NAMES cfitsio PATHS ${NUFLUX_SEARCH_DIRS} PATH_SUFFIXES lib lib64 NO_DEFAULT_PATH)
else()
  find_path(NUFLUX_INCLUDE_DIR nuflux/nuflux.h PATH_SUFFIXES include ../include)
  find_library(NUFLUX_LIBRARY NAMES nuflux PATH_SUFFIXES lib lib64 ../lib ../lib64)
  find_path(PHOTOSPLINE_INCLUDE_DIR photospline/splinetable.h PATH_SUFFIXES include ../include)
  find_library(PHOTOSPLINE_LIBRARY NAMES photospline PATH_SUFFIXES lib lib64 ../lib ../lib64)
  find_path(NUFLUX_CFITSIO_INCLUDE_DIR fitsio.h PATH_SUFFIXES include ../include)
  find_library(NUFLUX_CFITSIO_LIBRARY NAMES cfitsio PATH_SUFFIXES lib lib64 ../lib ../lib64)
endif()

mark_as_advanced(NUFLUX_INCLUDE_DIR NUFLUX_LIBRARY
                 PHOTOSPLINE_INCLUDE_DIR PHOTOSPLINE_LIBRARY
                 NUFLUX_CFITSIO_INCLUDE_DIR NUFLUX_CFITSIO_LIBRARY)

include(FindPackageHandleStandardArgs)
FIND_PACKAGE_HANDLE_STANDARD_ARGS(Nuflux REQUIRED_VARS
  NUFLUX_INCLUDE_DIR NUFLUX_LIBRARY
  PHOTOSPLINE_INCLUDE_DIR PHOTOSPLINE_LIBRARY
  NUFLUX_CFITSIO_INCLUDE_DIR NUFLUX_CFITSIO_LIBRARY)

if (NUFLUX_FOUND AND NOT TARGET Nuflux::Nuflux)
  add_library(Nuflux::Nuflux UNKNOWN IMPORTED)
  set_target_properties(Nuflux::Nuflux PROPERTIES
    IMPORTED_LOCATION "${NUFLUX_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${NUFLUX_INCLUDE_DIR};${PHOTOSPLINE_INCLUDE_DIR};${NUFLUX_CFITSIO_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES "${PHOTOSPLINE_LIBRARY};${NUFLUX_CFITSIO_LIBRARY}"
  )
endif()

mark_as_advanced(NUFLUX_FOUND)
