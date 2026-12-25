!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief  Creates the Prokyon input section
!> \author Hossam Elgabarty (hossam.elgabarty@upb.de), Omid Shayestehpour
!> \date   2025-09-20
! **************************************************************************************************
MODULE input_cp2k_prokyon

   !USE bibliography,                    ONLY: 
   USE cp_output_handling,              ONLY: cp_print_key_section_create,&
                                              medium_print_level
   USE cp_units,                        ONLY: cp_unit_to_cp2k
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_release,&
                                              section_type
   USE input_val_types,                 ONLY: char_t,&
                                              integer_t,&
                                              real_t,&
                                              lchar_t
   USE kinds,                           ONLY: dp, int_4
   USE string_utilities,                ONLY: s2a   

#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .FALSE.
   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_prokyon'

   PUBLIC :: create_otf_mlff_section

CONTAINS

! **************************************************************************************************
!> \brief Creates the input section OTF_MLFF, which controls Prokyon
!> \param section the section to create
!> \date 2025-09-20
!> \author Hossam Elgabarty (hossam.elgabarty@upb.de)
! **************************************************************************************************
   SUBROUTINE create_otf_mlff_section(section)
      TYPE(section_type), POINTER                        :: section, sub_section
      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="OTF_MLFF", &
                          description="Section controlling on-the-fly training of a machine-learning force"//&
                          " field. Model parameters that are not set here are taken from the Prokyon"//&
                          " input file (see INPUT_FILE) or from the defaults of Prokyon.", &
                          repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activate on-the-fly machine learning", &
                          usage="&OTF_MLFF T", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TRAIN", &
                          description="Train the model on the fly. If set to .FALSE., all forces are"//&
                          " predicted with the model from the restart file, without reference steps or"//&
                          " further training. This implies RESTART.", &
                          usage="TRAIN F", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RESTART", &
                          description="Continue with the model from the restart file, see RESTART_FILE."//&
                          " The training is resumed, unless TRAIN is set to .FALSE.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PREDICT_ENERGY", &
                          description="Use the ML model to predict the energy. If .FALSE., the model is"//&
                          " trained on and predicts only the forces, and the energy of predicted"//&
                          " steps is set to zero.", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PREDICT_STRESS", &
                          description="Use the ML model to predict the stress tensor. Required if "//&
                                      "STRESS_TENSOR is ANALYTICAL, for example in NPT or "//&
                                      "CELL_OPT runs.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      
      CALL keyword_create(keyword, __LOCATION__, name="NOISE_E", &
                          description="Energy noise per atom", &
                          usage="NOISE_E {REAL}", &                          
                          default_r_val=cp_unit_to_cp2k(value=0.05_dp, unit_str="kjmol"), &
                          unit_str="kjmol")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NOISE_F", &
                          description="Force noise per Cartesian component", &
                          usage="NOISE_F {REAL}", &                          
                          default_r_val=cp_unit_to_cp2k(value=5.0_dp, unit_str="kjmol*angstrom^-1"), &
                          unit_str="kjmol*angstrom^-1")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NOISE_S", &
                          description="Stress tensor noise", &
                          usage="NOISE_S {REAL}", &
                          default_r_val=cp_unit_to_cp2k(value=0.005_dp, unit_str="kjmol*angstrom^-3"), &
                          unit_str="kjmol*angstrom^-3")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ZBL_REPULSION", &
                          description="Ziegler-Biersack-Littmark (ZBL) nuclear repulsion at "//&
                                      "short distances. Subtracted from the reference forces, "//&
                                      "energies and stress tensors before training, added back to "//&
                                      "the predictions.", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_MEMORY", &
                          description="Memory in GiB that sizes xFlare's frame cap when FRAME_CAP"//&
                          " is -1.", &
                          usage="MAX_MEMORY 50.0", &
                          type_of_var=real_t, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)


      CALL keyword_create(keyword, __LOCATION__, name="FRAME_CAP", &
                          description="Maximum number of reference frames kept, together with their sparse"//&
                          " atom environments. -1 = automatic: about 200,000 atoms in all kept frames,"//&
                          " or from MAX_MEMORY; 0 = no cap; otherwise at least 2.", &
                          usage="FRAME_CAP 1000", &
                          default_i_val=-1_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      
      CALL keyword_create(keyword, __LOCATION__, name="FRAME_BUFFER", &
                          description="Number of frames above FRAME_CAP that triggers their removal down"//&
                          " to FRAME_CAP. Must be at least 1.", &
                          usage="FRAME_BUFFER 20", &
                          default_i_val=20_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)      


      CALL keyword_create(keyword, __LOCATION__, name="REF_THRESH", &
                          description="Force uncertainty threshold to trigger a reference calculation."//&
                          " The value depends on the employed trigger metric (set in the Prokyon"//&
                          " input file). The default metric is RMS_LOCAL (see Prokyon documentation).", &
                          usage="REF_THRESH 10.0", &
                          default_r_val=cp_unit_to_cp2k(value=10.0_dp, &
                          unit_str="kjmol*angstrom^-1"), &
                          unit_str="kjmol*angstrom^-1", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      
      CALL keyword_create(keyword, __LOCATION__, name="REF_INTERVAL", &
                          description="Interval between reference steps while RMS_LOCAL stays at REF_THRESH.", &
                          usage="REF_INTERVAL 15", &
                          default_i_val=15_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      
      CALL keyword_create(keyword, __LOCATION__, name="REF_EXPONENT", &
                          description="For RMS_LOCAL trigger metric: Exponent of the sum; "//&
                          "0 gives equidistant reference steps at each REF_INTERVAL", &
                          usage="REF_EXPONENT 6.0", &
                          default_r_val=6.0_dp, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      
      CALL keyword_create(keyword, __LOCATION__, name="REF_HISTORY", &
                          description="Number of past reference steps used to fit scaling factors", &
                          usage="REF_HISTORY 5", &
                          default_i_val= 5_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)


      CALL keyword_create(keyword, __LOCATION__, name="HIGH_ERR_THRESH", &
                          description="Force error threshold for selecting high-error atom"//&
                          " environments for adding to the sparse set.", &
                          usage="HIGH_ERR_THRESH 20.0", &
                          default_r_val=cp_unit_to_cp2k(value=20.0_dp, &
                          unit_str="kjmol*angstrom^-1"), &
                          unit_str="kjmol*angstrom^-1", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      
      
      ! CALL keyword_create(keyword, __LOCATION__, name="USE_QS_KIND", &
      !                     description="Use the atom kind string as written in the coordinates file to"//&
      !                     " define the chemical species. This allows e.g. treating different sets of carbon atoms"//&
      !                     " as different atomic species. The default behavior is to use the chemical element.", &
      !                     default_l_val=.FALSE., &
      !                     lone_keyword_l_val=.TRUE.)
      ! CALL section_add_keyword(section, keyword)
      ! CALL keyword_release(keyword)


      CALL keyword_create(keyword, __LOCATION__, name="PURGE_WFN_HISTORY", &
                          description="Purge the wave function history if this number of consecutive"//&
                          " steps is performed with the ML model.", &
                          default_i_val= 10_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      

      CALL keyword_create(keyword, __LOCATION__, name="REF_INITIAL", &
                          description="Force this number of training steps"//&
                          " before attempting any predictions", &
                          usage="REF_INITIAL {INTEGER}", &
                          default_i_val=2_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RESTART_FILE", &
                          description="Name of the restart file. The default is <PROJECT>-prokyon.restart."//&
                          " It is read if RESTART is set, and written during the training. Without"//&
                          " RESTART, a new file is started and an existing one is renamed.", &
                          usage="RESTART_FILE <FILENAME>", &
                          repeats=.FALSE., &
                          default_lc_val="", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INPUT_FILE", &
                          description="Optional: Prokyon input file.", &
                          usage="INPUT_FILE <FILENAME>", &
                          repeats=.FALSE., &
                          default_lc_val="", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OUTPUT_FILE", &
                          description="Name of the Prokyon log file. The default is"//&
                          " <PROJECT>_prokyonLog.log. It contains all messages of Prokyon. Errors and"//&
                          " warnings are also printed in the CP2K output, the other messages only if"//&
                          " PRINT_LEVEL is HIGH or DEBUG.", &
                          usage="OUTPUT_FILE <FILENAME>", &
                          repeats=.FALSE., &
                          default_lc_val="", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_THREADS", &
                          description="Maximum number of OpenMP threads used inside Prokyon. A warning is"//&
                          " printed if it is not set, because 1 thread can be slow. max_threads in the"//&
                          " Prokyon input file is ignored.", &
                          usage="MAX_THREADS {INTEGER}", &
                          default_i_val=1_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OPTIMIZE_HYPS", &
                          description="Perform a hyperparameter optimization after this number of"//&
                          " reference steps. Several numbers in increasing order can be given."//&
                          " 0 switches the optimization off.", &
                          usage="OPTIMIZE_HYPS 10 20 50", &
                          n_var=-1, default_i_vals=[10_int_4], &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! CALL keyword_create(keyword, __LOCATION__, name="OPTHYP_MAXSTEPS", &
      !                     description="Maximum number of optimization steps.", &
      !                     usage="OPTHYP_MAXSTEPS {INTEGER}", &
      !                     default_i_val=40_int_4, &
      !                     repeats=.FALSE.)                          
      ! CALL section_add_keyword(section, keyword)
      ! CALL keyword_release(keyword)

      ! CALL keyword_create(keyword, __LOCATION__, name="OPTHYP_THRESH", &
      !                     description="Optimizer convergence threshold.", &
      !                     usage="OPTHYP_THRESH {REAL}", &
      !                     default_r_val=10.0_dp, &
      !                     repeats=.FALSE.)
      ! CALL section_add_keyword(section, keyword)
      ! CALL keyword_release(keyword)

      ! CALL keyword_create(keyword, __LOCATION__, name="OPTHYP_RTRUST", &
      !                     description="Optimizer convergence threshold.", &
      !                     usage="OPTHYP_RTRUST {REAL}", &
      !                     default_r_val=0.1_dp, &
      !                     repeats=.FALSE.)                          
      ! CALL section_add_keyword(section, keyword)
      ! CALL keyword_release(keyword)

      !ToDo provide reference(s) for the descriptors and the kernel
      NULLIFY (sub_section)
      NULLIFY (keyword)
      CALL section_create(sub_section, __LOCATION__, name="DESCRIPTOR", &
           description="Warning: This feature is still under development."//&
                       " For now, please skip this subsection and use the"//&
                       " Prokyon input file."//&
                       NEW_LINE('A')//&
                       "Add a descriptor to the model. Can be repeated to"//&
                       " use multiple descriptors."//&
                       " If not specified, the defaults will be used or read from the"//&
                       " Prokyon input file.", &
                       repeats=.TRUE., n_keywords=6)

      CALL keyword_create(keyword, __LOCATION__, name="TYPE", &
           description="Specify the descriptor to be used. Currently supported values: "//&
                        "B1, B2, B2_SIMPLE, B2_NORM, B3, 2Body, 3Body, 3Body_w, 4Body. "//&
                        "The recommended (default) choice is B1 and B2 together. "//&
                        "Consult the Prokyon documentation for an up-to-date list of descriptors "//&
                        "and their recommended settings.", &
                        repeats=.FALSE., &
                        usage="TYPE <DESCRIPTOR NAME>", &
                        type_of_var=lchar_t)
      CALL section_add_keyword(sub_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NBAS_RAD", &
                          description="Number of radial basis functions", &
                          usage="NBAS_RAD {INTEGER}", &
                          default_i_val=12_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(sub_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LMAX", &
                          description="Maximum angular momentum", &
                          usage="LMAX {INTEGER}", &
                          default_i_val=3_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(sub_section, keyword)
      CALL keyword_release(keyword)      

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF", &
                          description="Radial cutoff for constructing the ACE descriptors", &
                          usage="CUTOFF {REAL}", &
                          default_r_val=cp_unit_to_cp2k(value=3.7_dp, unit_str="angstrom"), &
                          unit_str="angstrom",&
                          repeats=.FALSE.)
      CALL section_add_keyword(sub_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KERNEL_SIGMA", &
                          description="Specify the sigma value of the associated normalized dot product kernel.", &
                          usage="KERNEL_SIGMA {REAL}", &
                          default_r_val=cp_unit_to_cp2k(value=100.0_dp, unit_str="kjmol"), &
                          unit_str="kjmol",&
                          repeats=.FALSE.)
      CALL section_add_keyword(sub_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KERNEL_POW", &
                          description="Specify the exponent of the associated normalized dot product kernel.", &
                          usage="KERNEL_POW {INTEGER}", &
                          enum_i_vals=[1, 2, 3, 4], &
                          enum_c_vals=["1", "2", "3", "4"], &
                          default_i_val=2_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(sub_section, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, sub_section)
      CALL section_release(sub_section)

      ! !ToDo provide the citations
      ! NULLIFY (sub_section)
      ! NULLIFY (keyword)
      ! CALL section_create(sub_section, __LOCATION__, name="CUR", &
      !                     description="Sparsify the GPR model using CUR. This removes the atomic"//&
      !                                 "environments that are most strongly correlated with the weakest"//&
      !                                 "eigenvectors of the sparse total kernel.",&
      !                     repeats=.FALSE.)

      ! CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
      !                     description="Activate the CUR sparsification", &
      !                     usage="&CUR T", &
      !                     default_l_val=.FALSE., &
      !                     lone_keyword_l_val=.TRUE.)
      ! CALL section_add_keyword(sub_section, keyword)
      ! CALL keyword_release(keyword)

      ! CALL keyword_create(keyword, __LOCATION__, name="N_LOW", &
      !                     description="Maximum number of sparse environments to remove with CUR (default: 200)",&
      !                     usage="N_LOW {INTEGER}", &                          
      !                     default_i_val=200_int_4, &
      !                     repeats=.FALSE.)
      ! CALL section_add_keyword(sub_section, keyword)
      ! CALL keyword_release(keyword)

      ! CALL keyword_create(keyword, __LOCATION__, name="BUFFER", &
      !                     description="Minimum number of newly collected sparse environments before"//&
      !                                  " triggering a CUR sparsification (default: 100)",&
      !                     usage="BUFFER {INTEGER}", &
      !                     default_i_val=100_int_4, &
      !                     repeats=.FALSE.)
      ! CALL section_add_keyword(sub_section, keyword)
      ! CALL keyword_release(keyword)

      ! CALL keyword_create(keyword, __LOCATION__, name="L_SCORE", &
      !                     description="Eigenvalue cutoff for removing sparse environments (default: 1.0E-08)",&
      !                     usage="L_SCORE {REAL}", &
      !                     default_r_val=1.0E-08_dp, &
      !                     repeats=.FALSE.)
      ! CALL section_add_keyword(sub_section, keyword)
      ! CALL keyword_release(keyword)

      ! CALL section_add_subsection(section, sub_section)
      ! CALL section_release(sub_section)

   END SUBROUTINE create_otf_mlff_section

!~ ! **************************************************************************************************
!~ !> \brief Creates the print section
!~ !> \param section the section to create
!~ !> \date   2025-20-09
!~ !> \author Hossam Elgabarty (hossam.elgabarty@upb.de)
!~ ! **************************************************************************************************
!~    SUBROUTINE create_onfly_mlff_print_section(section)
!~       TYPE(section_type), POINTER                        :: section

!~       TYPE(keyword_type), POINTER                        :: keyword
!~       TYPE(section_type), POINTER                        :: print_key

!~       CPASSERT(.NOT. ASSOCIATED(section))
!~       CALL section_create(section, __LOCATION__, name="PRINT", &
!~                           description="Section of possible print output from Prokyon.", &
!~                           n_keywords=0, n_subsections=5, repeats=.FALSE.)

!~       NULLIFY (print_key, keyword)

!~       CALL cp_print_key_section_create(print_key, __LOCATION__, "ENERGIES", &
!~                                        description="Controls the printing of the MLFF energies.", &
!~                                        print_level=medium_print_level, common_iter_levels=1)
!~       CALL section_add_subsection(section, print_key)
!~       CALL section_release(print_key)

!~       CALL cp_print_key_section_create(print_key, __LOCATION__, "FORCES", &
!~                                        description="Controls the printing of the MLFF forces.", &
!~                                        print_level=medium_print_level, common_iter_levels=1)
!~       CALL section_add_subsection(section, print_key)
!~       CALL section_release(print_key)

!~       CALL cp_print_key_section_create(print_key, __LOCATION__, "FORCES_SIGMA", &
!~                                        description="Controls the printing of the STD per atom of the MLFF forces.", &
!~                                        print_level=medium_print_level, common_iter_levels=1)
!~       CALL section_add_subsection(section, print_key)
!~       CALL section_release(print_key)

!~       CALL cp_print_key_section_create(print_key, __LOCATION__, "EXTRAPOLATION", &
!~                                        description="If activated, output structures with high uncertainty "// &
!~                                        "in xyz-format", &
!~                                        print_level=medium_print_level, common_iter_levels=1)
!~       CALL section_add_subsection(section, print_key)
!~       CALL section_release(print_key)

!~       CALL cp_print_key_section_create(print_key, __LOCATION__, "SUM_FORCE", &
!~                                        description="If activated, output summed force over specified atoms. "// &
!~                                        "Used in Green-Kubo relation for friction at liquid-solid interfaces.", &
!~                                        print_level=medium_print_level, common_iter_levels=1)

!~    END SUBROUTINE create_onfly_mlff_print_section

END MODULE input_cp2k_prokyon
