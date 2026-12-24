!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2025 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief On-the-fly training of machine learning force fields with Gauss. Process Regression (GPR)
!> \author Hossam Elgabarty
! **************************************************************************************************

MODULE prokyon_interface_types
   USE kinds,                           ONLY: dp, default_path_length, int_4
   USE particle_list_types,             ONLY: particle_list_type
   USE ISO_C_BINDING,                   ONLY: C_CHAR, C_DOUBLE, C_INT, C_NULL_CHAR,&
                                              C_NULL_PTR, C_PTR, C_LOC, C_BOOL 
   USE message_passing,                 ONLY: mp_para_env_type

#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: prokyon_env_type!, prokyon_kernel_status_type
   
   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'prokyon_interface_types'

   ! We don't need the default values as these are handled in the input section,
   ! these are written for now just a reminder of typical starting values during testing
   TYPE prokyon_env_type
      LOGICAL                                            :: restart = .FALSE., &
                                                            do_fitting = .TRUE., &
                                                            do_energy = .TRUE., &
                                                            do_stress = .FALSE., &
                                                            do_cur = .FALSE., &
                                                            use_prokyon_forces = .FALSE., &
                                                            use_qs_kind = .FALSE., &
                                                            zbl = .TRUE.
      REAL(KIND=DP)                                      :: uncert = 0.0_dp, &
                                                            unc_env_thresh = 0.0_dp, &
                                                            dft_thresh = 0.0_dp, &
                                                            e_noise = 0.0_dp, & !kj/mol per atom
                                                            f_noise = 0.0_dp, &
                                                            s_noise = 0.0_dp, & !GPa
                                                            cur_l_score = 0.0_dp
      REAL(KIND=DP)                                      :: rscale=1.0_dp, fscale=1.0_dp, &
                                                            sscale=1.0_dp
                                                            !opthyp_thresh=0.0_dp, &
                                                            !opthyp_rtrust=0.0_dp
      INTEGER(C_INT)                                     :: ref_initial = 0, &
                                                            n_atoms, n_species, &
                                                            cur_buffer = 0_int_4, &
                                                            cur_n_low = 0_int_4, &
                                                            n_descriptors, &
                                                            md_step = -1_int_4, &
                                                            opthyp =0_int_4, &
                                                            !opthyp_maxsteps=0_int_4, &
                                                            n_threads = 1_int_4, &
                                                            last_qm_step = 0, &
                                                            pk_instance
      INTEGER                                            :: wf_memory = 10_int_4
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: descriptor_list, n_rad, &
                                                            l_max, kernel_pow
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:)          :: r_cutoff, kernel_sigma
      REAL(C_DOUBLE), DIMENSION(:), POINTER              :: forces, coords, uncertainty
      REAL(C_DOUBLE), DIMENSION(3, 3)                    :: stress_tensor, cell
      CHARACTER(LEN=default_path_length)                 :: restart_file !, input_file
      CHARACTER(LEN=2), ALLOCATABLE                      :: species_labels(:)
      TYPE(particle_list_type), POINTER                  :: particles => NULL()
      !TYPE(C_PTR)                                        :: mlsystem, mlmodel

      TYPE(mp_para_env_type), POINTER                    :: para_env
   END TYPE prokyon_env_type

CONTAINS

END MODULE prokyon_interface_types
