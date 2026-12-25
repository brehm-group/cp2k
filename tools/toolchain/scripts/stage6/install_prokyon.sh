#!/bin/bash -e

# TODO: Review and if possible fix shellcheck errors.
# shellcheck disable=all

[ "${BASH_SOURCE[0]}" ] && SCRIPT_NAME="${BASH_SOURCE[0]}" || SCRIPT_NAME=$0
SCRIPT_DIR="$(cd "$(dirname "$SCRIPT_NAME")/.." && pwd -P)"

prokyon_ver="0.1.0"
prokyon_sha256="4180d77c15921a79a8caf299f59a3bded06dba496a5ab7f9da319e90c6b82574"
prokyon_pkg="prokyon-${prokyon_ver}.tar.gz"
prokyon_urlpath="https://github.com/brehm-group/prokyon/archive/refs/tags"

# shellcheck source=/dev/null
source "${SCRIPT_DIR}"/common_vars.sh
source "${SCRIPT_DIR}"/tool_kit.sh
source "${SCRIPT_DIR}"/signal_trap.sh
source "${INSTALLDIR}"/toolchain.conf
source "${INSTALLDIR}"/toolchain.env

[ -f "${BUILDDIR}/setup_prokyon" ] && rm "${BUILDDIR}/setup_prokyon"

! [ -d "${BUILDDIR}" ] && mkdir -p "${BUILDDIR}"
cd "${BUILDDIR}"

case "$with_prokyon" in
  __INSTALL__)
    echo "==================== Installing Prokyon ===================="
    pkg_install_dir="${INSTALLDIR}/prokyon-${prokyon_ver}"
    install_lock_file="${pkg_install_dir}/install_successful"
    if verify_checksums "${install_lock_file}"; then
      echo "prokyon-${prokyon_ver} is already installed, skipping it."
    else
      if [ -f "${prokyon_pkg}" ] && checksum "${prokyon_sha256}" "${prokyon_pkg}"; then
        echo "${prokyon_pkg} is found and checksum is right"
      else
        download_pkg_from_urlpath "${prokyon_sha256}" "v${prokyon_ver}.tar.gz" \
          "${prokyon_urlpath}" "${prokyon_pkg}"
      fi
      echo "Installing from scratch into ${pkg_install_dir}"
      [ -d prokyon-${prokyon_ver} ] && rm -rf prokyon-${prokyon_ver}
      tar -xzf ${prokyon_pkg}
      cd prokyon-${prokyon_ver}

      # Prokyon uses -march=native by default, such a library may not run on other CPUs
      if [ "${TARGET_CPU}" = "native" ]; then
        prokyon_march_native="ON"
      else
        prokyon_march_native="OFF"
      fi

      # CMake always chooses the Intel threading layer of MKL, which must not be mixed with the GNU
      # one. Pass the libraries that CP2K uses, without ScaLAPACK and BLACS.
      prokyon_math_flags=()
      if [ "${MATH_MODE}" = "mkl" ]; then
        prokyon_blas=""
        for lib in $(echo "${MKL_LIBS}" | grep -oE -- '-lmkl_[a-z0-9_]+' | grep -vE 'scalapack|blacs'); do
          prokyon_blas+="${MKLROOT}/lib/intel64/lib${lib#-l}.so;"
        done
        prokyon_blas+="-lpthread;-lm;-ldl"
        prokyon_math_flags+=("-DCMAKE_DISABLE_FIND_PACKAGE_OpenBLAS=TRUE")
        prokyon_math_flags+=("-DBLAS_LIBRARIES=${prokyon_blas}" "-DLAPACK_LIBRARIES=${prokyon_blas}")
      fi

      mkdir -p build
      cd build
      cmake \
        -DCMAKE_INSTALL_PREFIX="${pkg_install_dir}" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_STATIC_LIB=OFF \
        -DUSE_MARCH_NATIVE=${prokyon_march_native} \
        "${prokyon_math_flags[@]}" \
        .. > cmake.log 2>&1 || tail_excerpt cmake.log
      make install -j $(get_nprocs) > make.log 2>&1 || tail_excerpt make.log
      write_checksums "${install_lock_file}" "${SCRIPT_DIR}/stage6/$(basename ${SCRIPT_NAME})"
    fi
    ;;
  __SYSTEM__)
    echo "==================== Finding Prokyon from system paths ===================="
    check_lib -lprokyon_omp "Prokyon"
    ;;
  __DONTUSE__) ;;
  *)
    echo "==================== Linking Prokyon to user paths ===================="
    pkg_install_dir="${with_prokyon}"
    check_dir "${pkg_install_dir}/lib"
    ;;
esac

if [ "$with_prokyon" != "__DONTUSE__" ]; then
  cat << EOF > "${BUILDDIR}/setup_prokyon"
export PROKYON_VER="${prokyon_ver}"
EOF
  if [ "$with_prokyon" != "__SYSTEM__" ]; then
    cat << EOF >> "${BUILDDIR}/setup_prokyon"
export PROKYON_ROOT="${pkg_install_dir}"
prepend_path LD_LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path LD_RUN_PATH "${pkg_install_dir}/lib"
prepend_path LIBRARY_PATH "${pkg_install_dir}/lib"
prepend_path CMAKE_PREFIX_PATH "${pkg_install_dir}"
EOF
  fi
  filter_setup "${BUILDDIR}/setup_prokyon" "${SETUPFILE}"
fi

load "${BUILDDIR}/setup_prokyon"
write_toolchain_env "${INSTALLDIR}"

cd "${ROOTDIR}"
report_timing "prokyon"
