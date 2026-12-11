// =========================================================================
// MDOODZ - Visco-Elasto-Plastic Thermo-Mechanical solver
//
// Copyright (C) 2022  MDOODZ Developper team
//
// This file is part of MDOODZ.
//
// MDOODZ is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// MDOODZ is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with MDOODZ.  If not, see <http://www.gnu.org/licenses/>.
// =========================================================================
#ifndef _GNU_SOURCE
#define _GNU_SOURCE 1
#endif
#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#include "time.h"
#include "cholmod.h"
#include "mdoodz-private.h"
#include "mdoodz.h"

#include "mdoodz-log.h"
#include "sys/resource.h"

#ifdef _OMP_
#include "omp.h"
#else
#define omp_get_thread_num()  0
#define omp_get_num_threads() 1
#define omp_get_wtime() clock()/CLOCKS_PER_SEC
#endif

/*--------------------------------------------------------------------------------------------------------------------*/
/*------------------------------------------------------ M-Doodz -----------------------------------------------------*/
/*--------------------------------------------------------------------------------------------------------------------*/

void RunMDOODZ(char *inputFileName, MdoodzSetup *setup) {

    mdoodz_log_init(NULL);

    LOG_INFO("********************************************************");
    LOG_INFO("************ Starting MDOODZ 7.0 simulation ************");
    LOG_INFO("********************************************************");

    // Apple Silicon (macOS 15+): suppress Accelerate's internal GCD thread pool
    // so it doesn't oversubscribe against our OpenMP threads. Per-thread setting.
#if defined(__APPLE__)
    {
        #include <dlfcn.h>
        typedef int (*blas_set_threading_fn_t)(unsigned int);
        blas_set_threading_fn_t blas_set = (blas_set_threading_fn_t)dlsym(RTLD_DEFAULT, "BLASSetThreading");
        if (blas_set != NULL) {
            // BLAS_THREADING_SINGLE_THREADED = 1
            int rc = blas_set(1);
            LOG_INFO("BLASSetThreading(SINGLE_THREADED) via dlsym = %d", rc);
        } else {
            LOG_INFO("BLASSetThreading not available (macOS<15)");
        }
    }
#endif

    Input inputFile   = ReadInputFile(inputFileName);

    mdoodz_log_reconfigure(&inputFile.model.log);
    char *BaseOutputFileName, *BaseParticleFileName;
    asprintf(&BaseOutputFileName, "Output");
    asprintf(&BaseParticleFileName, "Particles");

    // Open performance CSV
    FILE *perf_csv = fopen("perf.csv", "w");
    if (perf_csv) {
        fprintf(perf_csv, "step,wall_s,time_ma,rheology_s,assembly_s,solve_s,thermal_s,advection_s,free_surface_s,reseeding_s,melting_s,anisotropy_s,gse_s,output_s,interp_s,stokes_setup_s,nl_overhead_s,post_solve_s,nit,n_particles,neq_mom,neq_cont,peak_rss_mb,user_cpu_s,sys_cpu_s\n");
    }

    MdoodzInput input = (MdoodzInput){
            .model             = inputFile.model,
            .scaling           = inputFile.scaling,
            .materials         = inputFile.materials,
            .crazyConductivity = NULL,
            .flux              = NULL,
    };

    // Startup validation + registration for the optional SetGridDensity grid-override callback.
    // Semantics (see mdoodz.h SetGridDensity_f): when the callback is set it overrides
    // mesh->rho_n / mesh->rho_s at every rheology pass. To prevent silent conflict with the
    // phase-based density pipeline, refuse the combination of the callback with any non-zero
    // density_model on any phase.
    {
        SetGridDensity_f setrho_cb = (setup->SetParticles ? setup->SetParticles->SetGridDensity : NULL);
        if (setrho_cb != NULL) {
            for (int k = 0; k < input.materials.Nb_phases; k++) {
                if (input.materials.density_model[k] != 0) {
                    LOG_ERR("SetGridDensity callback is active but phase %d has density_model=%d. "
                            "Either remove the callback or set density_model = 0 on every phase.",
                            k, input.materials.density_model[k]);
                    exit(1);
                }
            }
        }
        RegisterSetGridDensityCallback(&input, setrho_cb);
    }

    if (input.model.free_surface) {
      input.flux = malloc(sizeof(LateralFlux));
      if (input.flux != NULL) {
        *input.flux = (LateralFlux){.east = -0.0e3, .west = -0.0e3};
          }
        input.stress = malloc(sizeof(LateralFlux));
        if (input.stress != NULL) {
            *input.stress = (LateralFlux){.east = -0.0e3, .west = -0.0e3};
        }
    }

    if (setup->MutateInput) {
      setup->MutateInput(&input);
      // Re-run the anisotropy database population after MutateInput so that
      // tests / scenario harnesses that flip ani_fstrain or aniso_db in the
      // mutate callback (post-input-file-parse) still get the per-phase
      // function pointer populated. Two cases handled:
      //   (a) ani_fstrain=2 or 3 + aniso_db=0 → auto-default to aniso_db=1
      //       (olivine). ani_fstrain=3 is "ani_fstrain=2 δ-dispatch +
      //       δ-relaxation", so it needs aniso_db > 0 just like ==2.
      //   (b) aniso_db>0 → always (re-)call ReadDataAnisotropy to populate
      //       the function pointer (parser didn't see the post-MutateInput
      //       value, so aniso_delta_fn[k] would still be NULL otherwise).
      // Idempotent: ReadDataAnisotropy just reassigns the function pointer.
      for (int k = 0; k < input.materials.Nb_phases; k++) {
        if ((input.materials.ani_fstrain[k] == 2 || input.materials.ani_fstrain[k] == 3) && input.materials.aniso_db[k] == 0) {
          input.materials.aniso_db[k] = 1;
        }
        if (input.materials.aniso_db[k] > 0) {
          ReadDataAnisotropy(&input.materials, &input.model, k,
                              input.materials.aniso_db[k], &input.scaling);
        }
      }
    }

    // ValidateSetup(setup, &input);
    input.model.L0 = input.model.xmax - input.model.xmin;

    LOG_INFO("*************************************");
    LOG_INFO("****** Allocate and initialise ******");
    LOG_INFO("*************************************");

    // Multi resolution allocation pointers
    grid mesh = GridAlloc(&input.model );
    int          Ncx = mesh.Nx - 1 , Ncz =  mesh.Nz - 1;

    // Persistent interpolation buffer pool (modes 1, 2)
    InterpBufPool *pool = NULL;
    if (input.model.interp_mode >= 1) {
#ifdef _OMP_
        int nthreads_pool = omp_get_max_threads();
#else
        int nthreads_pool = 1;
#endif
        pool = InterpBufPoolInit(&mesh, input.model.interp_mode, nthreads_pool);
    }

    // Initialise grid coordinates
    SetGridCoordinates( &mesh, &input.model, input.model.Nx, input.model.Nz );

    // Get grid indices
    GridIndices( &mesh );

    // Initialise data for logs of iterations
    Nparams Nmodel = NmodelAlloc(inputFile.Nmodel);

    bool NeedJacobian = input.model.Newton == 1 || input.model.anisotropy == 1;

    int IsFullNewton = input.model.Newton == 1;
    if (input.model.anisotropy  == 1) input.model.Newton = 1; // activate Newton context is anisotropy is activated
    int IsNewtonStep = input.model.Newton == 1;

    int num_threads = 1;
    #pragma omp parallel
    {
        num_threads = omp_get_num_threads();
    }
    LOG_INFO("Num threads = %03d", omp_get_num_threads());
    int cholmod_nthreads = (input.model.cholmod_threads == -1) ? num_threads : input.model.cholmod_threads;
    LOG_INFO("CHOLMOD threads: %d", cholmod_nthreads);

    LOG_INFO("*************************************");
    LOG_INFO("******* Initialize particles ********");
    LOG_INFO("*************************************");

    // Initialize and allocate particle fields
    markers particles = PartAlloc(inputFile.particles, &input.model );

    // Allocate marker chain
    markers      topo_chain, topo_chain_ini;
    surface      topo, topo_ini;
    if (input.model.free_surface == 1 ) AllocateMarkerChain( &topo,     &topo_chain, input.model );
    if (input.model.free_surface == 1 ) AllocateMarkerChain( &topo_ini, &topo_chain_ini, input.model );

    // Set new particle distribution
    int cent=1, vert=0, prop=1, interp=0, vxnodes=-1, vznodes=-2;

    // Initialize persistent thermal CHOLMOD solver (before irestart branch, used by both paths)
    DirectSolver ThermalSolver;
    cholmod_start( &ThermalSolver.c );
#if CHOLMOD_MAIN_VERSION >= 4
    ThermalSolver.c.nthreads_max = cholmod_nthreads;
#endif
    ThermalSolver.Analyze = 1;
    ThermalSolver.Lfact = NULL;

    if ( input.model.irestart == 0 ) {

      input.model.step = 0;
      input.model.time = 0.0;

        // Initialise particle fields
        PartInit( &particles, &input.model );

        if (input.crazyConductivity) {
          for (int n = 0; n < input.crazyConductivity->nPhases; n++) {
            const int    phase           = input.crazyConductivity->phases[n];
            const double k_crazy         = input.crazyConductivity->multiplier * input.materials.k[phase];
            input.materials.k_eff[phase] = k_crazy;
          }
          LOG_INFO("Running with crazy conductivity for the asthenosphere!!");
        }

        // Initial grid tags
        SetBCs(*setup->SetBCs, &input, &mesh, &topo);

        if (input.model.free_surface == 1 ) {

            // Define the horizontal position of the surface marker chain
            SetTopoChainHorizontalCoords( &topo,     &topo_chain, input.model, mesh, input.scaling );
            SetTopoChainHorizontalCoords( &topo_ini, &topo_chain_ini, input.model, mesh, input.scaling );

            // Define the vertical position of the surface marker chain
            BuildInitialTopography(*setup->BuildInitialTopography, &input, &topo_chain );
            BuildInitialTopography(*setup->BuildInitialTopography, &input, &topo_chain_ini );

            // Project topography on vertices
            InterpTopoPart2Grid( &topo, &topo_chain, input.model, mesh, input.scaling, mesh.xg_coord, 0 );

            // Marker chain polynomial fit
            MarkerChainPolyFit( &topo, &topo_chain, input.model, mesh );

            // Call cell flagging routine for free surface calculations
            CellFlagging( &mesh, input.model, topo, input.scaling );
        }

        // Set particles coordinates
        PutPartInBox( &particles, &mesh, input.model, topo, input.scaling );

        // Set phases on particles
        SetParticles(*setup->SetParticles, &input, &particles);

        MinMaxArray(particles.Vx, input.scaling.V, particles.Nb_part, "Vxp init" );
        MinMaxArray(particles.Vz, input.scaling.V, particles.Nb_part, "Vzp init" );
        MinMaxArray(particles.T, input.scaling.T, particles.Nb_part,  "Tp init" );
        MinMaxArray(particles.sxxd, input.scaling.S, particles.Nb_part, "sxxd part  ");
        MinMaxArray(particles.szzd, input.scaling.S, particles.Nb_part, "szzd part  ");
        MinMaxArray(particles.sxxd, input.scaling.S, particles.Nb_part, "sxz part  ");

        if (input.model.free_surface == 1 ) CleanUpSurfaceParticles( &particles, &mesh, topo, input.scaling );

        // Create phase percentage arrays
        if ( input.model.reseed_mode == 0 ) CountPartCell_OLD( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );
        if ( input.model.reseed_mode == 1 ) CountPartCell( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );
        if ( input.model.reseed_mode == 2 ) CountPartCell_v2( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );

        P2Mastah( &input.model, particles, input.materials.eta0, &mesh, mesh.eta_s, mesh.BCg.type,  0, 0, interp, vert, input.model.interp_stencil, pool);
        P2Mastah( &input.model, particles, input.materials.eta0, &mesh, mesh.eta_n, mesh.BCp.type,  0, 0, interp, cent, input.model.interp_stencil, pool);

        P2Mastah( &input.model, particles, particles.noise, &mesh, mesh.noise_s, mesh.BCg.type,  1, 0, interp, vert, input.model.interp_stencil, pool);
        P2Mastah( &input.model, particles, particles.noise, &mesh, mesh.noise_n, mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);

        P2Mastah( &input.model, particles, particles.T,  &mesh, mesh.T , mesh.BCp.type,  1, 0, interp, cent, 1, pool);
        P2Mastah( &input.model, particles, input.materials.Cp, &mesh, mesh.Cp, mesh.BCp.type,  0, 0, interp, cent, 1, pool);

        P2Mastah( &input.model, particles, input.materials.k_eff, &mesh, mesh.kx, mesh.BCu.type,  0, 0, interp, vxnodes, 1, pool);
        P2Mastah( &input.model, particles, input.materials.k_eff, &mesh, mesh.kz, mesh.BCv.type,  0, 0, interp, vznodes, 1, pool);

        if (input.model.noisy == 1 ) {
            MinMaxArray( mesh.u_in, input.scaling.V, (mesh.Nx)*(mesh.Nz+1),   "Vx. grid" );
            MinMaxArray( mesh.v_in, input.scaling.V, (mesh.Nx+1)*(mesh.Nz),   "Vz. grid" );
            MinMaxArray( mesh.p_in, input.scaling.S, (mesh.Nx-1)*(mesh.Nz-1), "       P" );
        }
        if (input.crazyConductivity) {
          for (int n = 0; n < input.crazyConductivity->nPhases; n++) {
            const int    phase           = input.crazyConductivity->phases[n];
            const double k_crazy         = input.crazyConductivity->multiplier * input.materials.k[phase];
            input.materials.k_eff[phase] = k_crazy;
          }
          LOG_INFO("Running with crazy conductivity for the asthenosphere!!");
        }
        // Initial solution fields
        SetBCs(*setup->SetBCs, &input, &mesh, &topo);

        if (input.model.mechanical == 1) {
            InitialiseSolutionFields( &mesh, &input.model );
        }
        else {
            P2Mastah( &input.model, particles, particles.Vx, &mesh, mesh.u_in, mesh.BCu.type,  1, 0, interp, vxnodes, 1, pool);
            P2Mastah( &input.model, particles, particles.Vz, &mesh, mesh.v_in, mesh.BCv.type,  1, 0, interp, vznodes, 1, pool);
            ApplyBC( &mesh, &input.model );
        }

        MinMaxArray( mesh.u_in, input.scaling.V, (mesh.Nx)*(mesh.Nz+1),   "Vx. grid" );
        MinMaxArray( mesh.v_in, input.scaling.V, (mesh.Nx+1)*(mesh.Nz),   "Vz. grid" );
        MinMaxArray( mesh.p_in, input.scaling.S, (mesh.Nx-1)*(mesh.Nz-1), "       P" );

        LOG_INFO("*************************************");
        LOG_INFO("****** Initialize temperature *******");
        LOG_INFO("*************************************");

        // Get energy and related material parameters from particles
        P2Mastah( &input.model, particles, input.materials.k_eff, &mesh, mesh.kx, mesh.BCu.type,  0, 0, interp, vxnodes, 1, pool);
        P2Mastah( &input.model, particles, input.materials.k_eff, &mesh, mesh.kz, mesh.BCv.type,  0, 0, interp, vznodes, 1, pool);
        P2Mastah( &input.model, particles, particles.T,     &mesh, mesh.T , mesh.BCp.type,  1, 0, interp, cent, 1, pool);
        P2Mastah( &input.model, particles, input.materials.Cp,    &mesh, mesh.Cp, mesh.BCp.type,  0, 0, interp, cent, 1, pool);
        P2Mastah( &input.model, particles, input.materials.Qr,    &mesh, mesh.Qr, mesh.BCp.type,  0, 0, interp, cent, 1, pool);

        SetBCs(*setup->SetBCs, &input, &mesh, &topo);
        UpdateDensity( &mesh, &particles, &input.materials, &input.model, &input.scaling );
        if (input.model.initial_cooling == 1 ) ThermalSteps(   &mesh, input.model, mesh.rhs_t, &particles, input.model.cooling_duration, input.scaling, &ThermalSolver );
        if (input.model.therm_perturb   == 1 ) SetThermalPert( &mesh, input.model, input.scaling );
        Interp_Grid2P_centroids2( particles, particles.T,    &mesh, mesh.T, mesh.xvz_coord,  mesh.zvx_coord,  mesh.Nx-1, mesh.Nz-1, mesh.BCt.type, &input.model );
        ArrayEqualArray( mesh.T0_n, mesh.T, (mesh.Nx-1)*(mesh.Nz-1) );

        //--------------------------------------------------------------------------------------------------------
        LOG_INFO("*************************************");
        LOG_INFO("******** Initialize stresses ********");
        LOG_INFO("*************************************");
        
        // stresses on particles should have been set in SetParticles, so here we only have to interpolate to the mesh
        P2Mastah( &input.model, particles, particles.sxxd,   &mesh, mesh.sxxd0, mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
        P2Mastah( &input.model, particles, particles.szzd,   &mesh, mesh.szzd0, mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
        P2Mastah( &input.model, particles, particles.sxz,    &mesh, mesh.sxz0,  mesh.BCg.type,  1, 0, interp, vert, input.model.interp_stencil, pool);

        MinMaxArrayTag( mesh.sxxd0, input.scaling.S,   (mesh.Nx-1)*(mesh.Nz-1), "Sxx initial ", mesh.BCp.type );
        MinMaxArrayTag( mesh.szzd0, input.scaling.S,   (mesh.Nx-1)*(mesh.Nz-1), "Szz initial ", mesh.BCp.type );


        LOG_INFO("*************************************");
        LOG_INFO("******** Initialize pressure ********");
        LOG_INFO("*************************************");

        // Compute deviatoric strain rate tensor components
        ApplyBC( &mesh, &input.model );
        StrainRateComponents( &mesh, input.scaling, &input.model );

        // Iterate on pressure and density
        for (int iter=0; iter<10; iter++) {

            // Compute density
            UpdateDensity( &mesh, &particles, &input.materials, &input.model, &input.scaling );
            if (input.model.free_surface == 1 ) SurfaceDensityCorrection( &mesh, input.model, topo, input.scaling  );

            // Compute pressure
            ComputeLithostaticPressure( &mesh, &input.model, input.materials.rho[0], input.scaling, 1 );
            Interp_Grid2P_centroids2( particles, particles.P,    &mesh, mesh.p_lith, mesh.xvz_coord,  mesh.zvx_coord,  mesh.Nx-1, mesh.Nz-1, mesh.BCp.type, &input.model );
            P2Mastah( &input.model, particles, particles.P,     &mesh, mesh.p_in , mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
            ArrayEqualArray( mesh.p_in, mesh.p_lith,  (mesh.Nx-1)*(mesh.Nz-1) );
            ArrayEqualArray( mesh.p0_n, mesh.p_lith,  (mesh.Nx-1)*(mesh.Nz-1) );
            MinMaxArrayTag( mesh.p_in, input.scaling.S,   (mesh.Nx-1)*(mesh.Nz-1), "P initial ", mesh.BCp.type );
        }

        // Interpolate pressure from centroids to vertices
        InterpCentroidsToVerticesDouble( mesh.p0_n, mesh.p0_s, &mesh, &input.model );

        LOG_INFO("****************************************");
        LOG_INFO("******* Initialize melt fraction *******");
        LOG_INFO("****************************************");
        if (input.model.melting == 1 ) {
            MeltFractionGrid( &mesh, &particles, &input.materials, &input.model, &input.scaling );
            Interp_Grid2P_centroids2( particles, particles.phi,    &mesh, mesh.phi_n, mesh.xvz_coord,  mesh.zvx_coord,  mesh.Nx-1, mesh.Nz-1, mesh.BCp.type, &input.model );
        }

        LOG_INFO("*************************************");
        LOG_INFO("******* Initialize grain size *******");
        LOG_INFO("*************************************");
        InitialiseGrainSizeParticles( &particles, &input.materials );
        InitialiseAnisoDeltaParticles( &particles, &input.materials );
        P2Mastah( &input.model, particles, particles.d,     &mesh, mesh.d_n , mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
        ArrayEqualArray( mesh.d0_n, mesh.d_n,  (mesh.Nx-1)*(mesh.Nz-1) );

        LOG_INFO("*************************************");
        LOG_INFO("******** Initialize density *********");
        LOG_INFO("*************************************");
        UpdateDensity( &mesh, &particles, &input.materials, &input.model, &input.scaling );
        if (input.model.free_surface == 1 ) SurfaceDensityCorrection( &mesh, input.model, topo, input.scaling  );
        Interp_Grid2P_centroids2( particles, particles.rho,    &mesh, mesh.rho_n, mesh.xvz_coord,  mesh.zvx_coord,  mesh.Nx-1, mesh.Nz-1, mesh.BCp.type, &input.model );

        LOG_INFO("*************************************");
        LOG_INFO("****** Initialize composition *******");
        LOG_INFO("*************************************");
        P2Mastah( &input.model, particles, particles.X,     &mesh, mesh.X0_n , mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
        P2Mastah( &input.model, particles, particles.X,     &mesh, mesh.X0_s , mesh.BCg.type,  1, 0, interp, vert, input.model.interp_stencil, pool);
        ArrayEqualArray( mesh.X_n, mesh.X0_n,  (mesh.Nx-1)*(mesh.Nz-1) );

        if (input.model.anisotropy == 1 ) {
            InitialiseDirectorVector ( &mesh, &particles, &input.model, &input.materials, input.scaling.L);
            P2Mastah( &input.model, particles, NULL, &mesh, mesh.d1_n,    mesh.BCp.type, -1, 0, interp, cent, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, NULL, &mesh, mesh.d2_n,    mesh.BCp.type, -2, 0, interp, cent, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, NULL, &mesh, mesh.angle_n, mesh.BCp.type, -3, 0, interp, cent, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, NULL, &mesh, mesh.d1_s,    mesh.BCg.type, -1, 0, interp, vert, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, NULL, &mesh, mesh.d2_s,    mesh.BCg.type, -2, 0, interp, vert, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, NULL, &mesh, mesh.angle_s, mesh.BCg.type, -3, 0, interp, vert, input.model.interp_stencil, pool);
            FiniteStrainAspectRatio ( &mesh, input.scaling, input.model, &particles, &input.materials );
        }

        LOG_INFO("*************************************");
        LOG_INFO("******* Initialize viscosity ********");
        LOG_INFO("*************************************");

        // Compute anisotropy factor, shear modulus, expansivity, compressibility, cohesion and friction angle on the grid
        CohesionFrictionDilationGrid( &mesh, &particles, input.materials, input.model, input.scaling );
        if ( input.model.anisotropy == 1 ) UpdateAnisoFactor( &mesh, &input.materials, &input.model, &input.scaling);
        ShearModCompExpGrid( &mesh, &input.materials, &input.model, input.scaling );
        Interp_Grid2P_centroids2( particles, particles.P,    &mesh, mesh.p_in, mesh.xvz_coord,  mesh.zvx_coord,  mesh.Nx-1, mesh.Nz-1, mesh.BCp.type, &input.model );
        Interp_Grid2P_centroids2( particles, particles.T,    &mesh, mesh.T,    mesh.xvz_coord,  mesh.zvx_coord,  mesh.Nx-1, mesh.Nz-1, mesh.BCt.type, &input.model );
        if (input.model.anisotropy==0) NonNewtonianViscosityGrid(      &mesh, &input.materials, &input.model, Nmodel, &input.scaling, 0 );
        if (input.model.anisotropy==1) NonNewtonianViscosityGridAniso( &mesh, &input.materials, &input.model, Nmodel, &input.scaling, 0 );

        // Print informations!
        LOG_INFO("Number of phases : %d", input.model.Nb_phases);
        if (input.model.noisy == 1 ) {
            MinMaxArrayTag( mesh.d0_n,       input.scaling.L,   (mesh.Nx-1)*(mesh.Nz-1), "d0        ", mesh.BCp.type );
            MinMaxArrayTag( mesh.d_n,        input.scaling.L,   (mesh.Nx-1)*(mesh.Nz-1), "d         ", mesh.BCp.type );
            MinMaxArrayTag( mesh.p_lith,     input.scaling.S,   (mesh.Nx-1)*(mesh.Nz-1), "P litho   ", mesh.BCp.type );
            MinMaxArrayTag( mesh.p0_n,       input.scaling.S,   (mesh.Nx-1)*(mesh.Nz-1), "P old     ", mesh.BCp.type );
            MinMaxArrayTag( mesh.p_in,       input.scaling.S,   (mesh.Nx-1)*(mesh.Nz-1), "P         ", mesh.BCp.type );
            MinMaxArrayTag( mesh.T,          input.scaling.T,   (mesh.Nx-1)*(mesh.Nz-1), "T         ", mesh.BCp.type );
            MinMaxArrayTag( mesh.mu_s,       input.scaling.S,   (mesh.Nx-0)*(mesh.Nz-0), "mu_s      ", mesh.BCg.type );
            MinMaxArrayTag( mesh.mu_n,       input.scaling.S,   (mesh.Nx-1)*(mesh.Nz-1), "mu_n      ", mesh.BCp.type );
            MinMaxArrayTag( mesh.eta_s,      input.scaling.eta, (mesh.Nx-0)*(mesh.Nz-0), "eta_s     ", mesh.BCg.type );
            MinMaxArrayTag( mesh.eta_n,      input.scaling.eta, (mesh.Nx-1)*(mesh.Nz-1), "eta_n     ", mesh.BCp.type );
            MinMaxArrayTag( mesh.eta_phys_s, input.scaling.eta, (mesh.Nx-0)*(mesh.Nz-0), "eta_phys_s", mesh.BCg.type );
            MinMaxArrayTag( mesh.eta_phys_n, input.scaling.eta, (mesh.Nx-1)*(mesh.Nz-1), "eta_phys_n", mesh.BCp.type );
            MinMaxArrayTag( mesh.rho_s,      input.scaling.rho, (mesh.Nx-0)*(mesh.Nz-0), "rho_s     ", mesh.BCg.type );
            MinMaxArrayTag( mesh.rho_n,      input.scaling.rho, (mesh.Nx-1)*(mesh.Nz-1), "rho_n     ", mesh.BCp.type );
            MinMaxArrayTag( mesh.X_n,        1.0,               (mesh.Nx-1)*(mesh.Nz-1), "X_n       ", mesh.BCp.type );
            MinMaxArrayTag( mesh.X0_n,       1.0,               (mesh.Nx-1)*(mesh.Nz-1), "X0_n      ", mesh.BCp.type );
            MinMaxArrayTag( mesh.X0_s,       1.0,               (mesh.Nx-0)*(mesh.Nz-0), "X0_s      ", mesh.BCg.type );
            MinMaxArrayTag( mesh.phi0_n,     1.0,               (mesh.Nx-1)*(mesh.Nz-1), "phi0_n    ", mesh.BCp.type );
            MinMaxArrayTag( mesh.phi_n,      1.0,               (mesh.Nx-1)*(mesh.Nz-1), "phi_n     ", mesh.BCp.type );
            MinMaxArray(particles.X, 1.0, particles.Nb_part, "X part" );
            if ( input.model.anisotropy == 1 ) {
                MinMaxArrayTag( mesh.FS_AR_n,  1.0,   (mesh.Nx-1)*(mesh.Nz-1),      "FS_AR_n   ", mesh.BCp.type );
                MinMaxArrayTag( mesh.FS_AR_s,  1.0,   (mesh.Nx)*(mesh.Nz),          "FS_AR_s   ", mesh.BCg.type );
                MinMaxArrayTag( mesh.angle_n,  180/M_PI,   (mesh.Nx-1)*(mesh.Nz-1), "angle_n   ", mesh.BCp.type );
                MinMaxArrayTag( mesh.angle_s,  180/M_PI,   (mesh.Nx)*(mesh.Nz),     "angle_s   ", mesh.BCg.type );
                MinMaxArray(particles.nx, 1.0, particles.Nb_part,                   "nx        " );
                MinMaxArray(particles.nz, 1.0, particles.Nb_part,                   "nz        " );
            }
            if (input.model.marker_noise == 1) MinMaxArrayTag( mesh.noise_s, 1.0, (mesh.Nx-0)*(mesh.Nz-0), "noise_s     ", mesh.BCg.type );
            if (input.model.marker_noise == 1) MinMaxArrayTag( mesh.noise_n, 1.0, (mesh.Nx-1)*(mesh.Nz-1), "noise_n     ", mesh.BCp.type );
            for (int p=0; p< input.model.Nb_phases; p++) {
                LOG_DBG("Phase number %d:", p);
                MinMaxArrayTag( mesh.phase_perc_n[p],    1.0, (mesh.Nx-1)*(mesh.Nz-1), "ph_n      ", mesh.BCp.type );
                MinMaxArrayTag( mesh.phase_perc_s[p],    1.0, (mesh.Nx-0)*(mesh.Nz-0), "ph_s      ", mesh.BCg.type );
            }
        }

        LOG_INFO("*************************************");
        LOG_INFO("******** Initialize timestep ********");
        LOG_INFO("*************************************");

        DefineInitialTimestep( &input.model, &mesh, particles, input.materials, input.scaling );

        if (input.model.track_T_P_x_z == 1 ) {
            ArrayEqualArray( particles.T0,   particles.T, particles.Nb_part );
            ArrayEqualArray( particles.P0,   particles.P, particles.Nb_part );
            ArrayEqualArray( particles.x0,   particles.x, particles.Nb_part );
            ArrayEqualArray( particles.z0,   particles.z, particles.Nb_part );
            ArrayEqualArray( particles.Tmax, particles.T, particles.Nb_part );
            ArrayEqualArray( particles.Pmax, particles.P, particles.Nb_part );
        }
        ComputeMeanQuantitesForTimeSeries( &mesh );
        LogTimeSeries( &mesh, input.model, input.scaling );

        LOG_INFO("*************************************");
        LOG_INFO("*** Write initial file or restart ***");
        LOG_INFO("*************************************");

        // Write initial output
        if ( input.model.writer == 1 ) {
            WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, BaseOutputFileName, input.materials, input.scaling );
            if (input.model.writer_markers == 1 ) WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, BaseParticleFileName, input.materials, input.scaling );
        }

        // Generate deformation maps
        if (input.model.deformation_maps == 1 ) GenerateDeformationMaps( &mesh, &input.materials, &input.model, Nmodel, &input.scaling );
        particles.Nb_part_ini = particles.Nb_part;
    }
    else {
        // Which step do we restart from (BreakpointXXXX.dat)
        input.model.step = input.model.istep;
        LOG_INFO("Restarting from step number %05d...", input.model.step);
        LoadBreakpointParticles( &particles, &mesh, &topo_chain, &topo_chain_ini, &input.model, &topo, &topo_ini, input.scaling  );
        SetGridCoordinates( &mesh, &input.model, input.model.Nx, input.model.Nz ); // Overwrite previous grid
    }
    Initialise1DArrayDouble( mesh.X_n,     (input.model.Nx-1)*(input.model.Nz-1), 0.0 );
    Initialise1DArrayDouble( mesh.X_s,     (input.model.Nx-0)*(input.model.Nz-0), 0.0 );


    //------------------------------------------------------------------------------------------------------------------------------//
    //------------------------------------------------------------------------------------------------------------------------------//
    //                                             TIME LOOP : en avant les Doud'series !
    //------------------------------------------------------------------------------------------------------------------------------//
    //------------------------------------------------------------------------------------------------------------------------------//

    input.model.step += 1;

    FILE        *GNUplotPipe;
    if (input.model.gnuplot_log_res == 1 ) GNUplotPipe = popen ("gnuplot -persistent", "w");

    SparseMat    Stokes, Jacob;
    SparseMat    StokesA, StokesB, StokesC, StokesD;
    SparseMat    JacobA,  JacobB,  JacobC,  JacobD;
    DirectSolver CholmodSolver;
    for (; (input.model.t_end > 0 ? input.model.time < input.model.t_end : input.model.step <= input.model.Nt); input.model.step++) {

        mdoodz_log_set_step(input.model.step);
        mdoodz_log_set_model_time(input.model.time * input.scaling.t, input.model.time_unit);

        // Per-subsystem timing accumulators (reset each timestep)
        double dt_thermal = 0, dt_advection = 0, dt_free_surface = 0, dt_reseeding = 0;
        double dt_melting = 0, dt_anisotropy = 0, dt_gse = 0, dt_output = 0;
        double dt_interp = 0, dt_stokes_setup = 0, dt_nl_overhead = 0, dt_post_solve = 0;
        double t_post_solve0 = 0;

        LOG_INFO("*****************************************************");
        LOG_INFO("****************** Time step %05d ******************", input.model.step);
        LOG_INFO("*****************************************************");

        //------------------------------------------------------------------------------------------------------------------------------//

        // Inject dikes and sills
        if (input.model.inject_dikes == 1)
        {
            if (input.model.time <= input.model.injection_start + input.model.injection_period)
            {
                InjectDikesAndSills(&particles, &input);
            }
        }

        TransmutateMarkers(&particles, &input.materials, input.scaling.T);

        // pipo: loading before advection and phase change swich: ----
        if (input.model.time_advection_start > 0.0) {
            UpdateAdvectionMode( input.scaling, &input.model );
            LOG_DBG("model.advection in MainDOODZ = %d", input.model.advection);
        }

        if (input.model.time_switch_phase > 0.0) {
                UpdateParticlePhase( &mesh, input.scaling, &input.model, &particles, &input.materials );
        }
        // pipo: loading before advection and phase change swich: ----
        
        clock_t t_omp_step = (double)omp_get_wtime();

        LOG_INFO(GREEN "Initial number of particles = %d --- max allowed: %d" RESET, particles.Nb_part_ini, particles.Nb_part_max);

        // Old time step
        input.model.dt0 = input.model.dt;

        // Define new time step
        EvaluateCourantCriterion( mesh.u_in, mesh.v_in, &input.model, input.scaling, &mesh, 0 );
        input.model.time += input.model.dt;
        LOG_INFO("Selected dt = %2.2e", input.model.dt* input.scaling.t);

        // Save initial dt
        input.model.dt0 = input.model.dt;

        // Track particule generation index
        Initialise1DArrayInt( particles.generation,   particles.Nb_part  , 0 );
        
        //------------------------------------------------------------------------------------------------------------------------------//

        // Remove particles that would be above the surface
        if (input.model.free_surface == 1 ) {
            CleanUpSurfaceParticles( &particles, &mesh, topo, input.scaling );
            CellFlagging( &mesh, input.model, topo, input.scaling );
            ArrayEqualArray(     topo.height0,     topo.height, mesh.Nx );
            ArrayEqualArray( topo_ini.height0, topo_ini.height, mesh.Nx );
            ArrayEqualArray( topo_chain.z0, topo_chain.z, topo_chain.Nb_part ); // save old z
            ArrayEqualArray( topo_chain_ini.z0, topo_chain_ini.z, topo_chain.Nb_part ); // save old z
        }

        // Interpolate material properties from particles to nodes
        double t_omp = omp_get_wtime();

        // Energy - interpolate thermal parameters and advected energy

        // Batch 1 (cent, stencil=1): Cp, Qr, T0_n, divth0_n
        if (pool && pool->interp_mode == 3) {
            P2MastahField flds[16]; int nf = 0;
            flds[nf++] = (P2MastahField){ input.materials.Cp,  mesh.Cp,       mesh.BCp.type, 0, 0, 0, 1 };
            flds[nf++] = (P2MastahField){ input.materials.Qr,  mesh.Qr,       mesh.BCp.type, 0, 0, 0, 1 };
            flds[nf++] = (P2MastahField){ particles.T,         mesh.T0_n,     mesh.BCp.type, 1, 0, 0, 1 };
            flds[nf++] = (P2MastahField){ particles.divth,     mesh.divth0_n, mesh.BCp.type, 1, 0, 0, 1 };
            P2Mastah_Fused(&input.model, particles, &mesh, cent, 1, flds, nf, pool);
        } else {
            // Get energy and related material parameters from particles
            P2Mastah( &input.model, particles, input.materials.Cp,     &mesh, mesh.Cp,     mesh.BCp.type,  0, 0, interp, cent, 1, pool);
            P2Mastah( &input.model, particles, input.materials.Qr,     &mesh, mesh.Qr,     mesh.BCp.type,  0, 0, interp, cent, 1, pool);
            // Get T and dTdt from previous step from particles
            P2Mastah( &input.model, particles, particles.T,     &mesh, mesh.T0_n,     mesh.BCp.type,  1, 0, interp, cent, 1, pool);
            P2Mastah( &input.model, particles, particles.divth, &mesh, mesh.divth0_n, mesh.BCp.type,  1, 0, interp, cent, 1, pool);
        }

        // Get dissipative work-rate from previous step
        P2Mastah( &input.model, particles, particles.Wdiss,     &mesh, mesh.Wdiss_n,   mesh.BCp.type,  1, 0, interp, cent, 1, pool);
        P2Mastah( &input.model, particles, particles.Wdiss,     &mesh, mesh.Wdiss_s,   mesh.BCg.type,  1, 0, interp, vert, 1, pool);
        P2Mastah( &input.model, particles, particles.Eii_pwl,   &mesh, mesh.Eii_pwl_n, mesh.BCp.type,  1, 0, interp, cent, 1, pool);
        P2Mastah( &input.model, particles, particles.Eii_pwl,   &mesh, mesh.Eii_pwl_s, mesh.BCg.type,  1, 0, interp, vert, 1, pool);

        if (input.model.anisotropy == 1 ) {
            // Get damaged volumes from previous step
            P2Mastah( &input.model, particles, particles.Vdam,     &mesh, mesh.Vdam_n,   mesh.BCp.type,  1, 0, interp, cent, 1, pool);
            P2Mastah( &input.model, particles, particles.Vdam,     &mesh, mesh.Vdam_s,   mesh.BCg.type,  1, 0, interp, vert, 1, pool);
        }

        // Singletons: kx (vxnodes), kz (vznodes) — not fused
        P2Mastah ( &input.model, particles, input.materials.k_eff, &mesh, mesh.kx, mesh.BCu.type,  0, 0, interp, vxnodes, 1, pool);
        P2Mastah ( &input.model, particles, input.materials.k_eff, &mesh, mesh.kz, mesh.BCv.type,  0, 0, interp, vznodes, 1, pool);

        // Make sure T is up to date for rheology evaluation
        ArrayEqualArray( mesh.T, mesh.T0_n, (mesh.Nx-1)*(mesh.Nz-1) );

        //-----------------------------------------------------------------------------------------------------------
        // Batch 2a (cent, stencil=interp): p0_n, phi0_n, [sxxd0, szzd0 if elastic]
        // Batch 2b (vert, stencil=interp): p0_s, [sxz0 if elastic]
        if (pool && pool->interp_mode == 3) {
            // Centroid batch
            P2MastahField flds_c[16]; int nfc = 0;
            flds_c[nfc++] = (P2MastahField){ particles.P,   mesh.p0_n,   mesh.BCp.type, 1, 0, 0, input.model.interp_stencil };
            flds_c[nfc++] = (P2MastahField){ particles.phi, mesh.phi0_n, mesh.BCp.type, 1, 0, 0, input.model.interp_stencil };
            if (input.model.elastic == 1) {
                flds_c[nfc++] = (P2MastahField){ particles.sxxd, mesh.sxxd0, mesh.BCp.type, 1, 0, 0, input.model.interp_stencil };
                flds_c[nfc++] = (P2MastahField){ particles.szzd, mesh.szzd0, mesh.BCp.type, 1, 0, 0, input.model.interp_stencil };
            }
            P2Mastah_Fused(&input.model, particles, &mesh, cent, input.model.interp_stencil, flds_c, nfc, pool);
            // Vertex batch
            P2MastahField flds_v[16]; int nfv = 0;
            flds_v[nfv++] = (P2MastahField){ particles.P, mesh.p0_s, mesh.BCg.type, 1, 0, 0, input.model.interp_stencil };
            if (input.model.elastic == 1) {
                flds_v[nfv++] = (P2MastahField){ particles.sxz, mesh.sxz0, mesh.BCg.type, 1, 0, 0, input.model.interp_stencil };
            }
            P2Mastah_Fused(&input.model, particles, &mesh, vert, input.model.interp_stencil, flds_v, nfv, pool);

            if (input.model.elastic == 1) {
                InterpCentroidsToVerticesDouble( mesh.sxxd0, mesh.sxxd0_s, &mesh, &input.model );
                InterpCentroidsToVerticesDouble( mesh.szzd0, mesh.szzd0_s, &mesh, &input.model );
                InterpVerticesToCentroidsDouble( mesh.sxz0_n,  mesh.sxz0,  &mesh, &input.model );
                ShearModCompExpGrid( &mesh, &input.materials, &input.model, input.scaling );
            }
        } else {
            // Interp P --> p0_n , p0_s
            P2Mastah( &input.model, particles, particles.P,   &mesh, mesh.p0_n,  mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, particles.P,   &mesh, mesh.p0_s,  mesh.BCg.type,  1, 0, interp, vert, input.model.interp_stencil, pool);
            // Interpolate Melt fraction
            P2Mastah( &input.model, particles, particles.phi,   &mesh, mesh.phi0_n , mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
            // Elasticity - interpolate advected/rotated stresses
            if  (input.model.elastic == 1 ) {
                P2Mastah( &input.model, particles, particles.sxxd,    &mesh, mesh.sxxd0, mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
                P2Mastah( &input.model, particles, particles.szzd,    &mesh, mesh.szzd0, mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
                P2Mastah( &input.model, particles, particles.sxz,     &mesh, mesh.sxz0,  mesh.BCg.type,  1, 0, interp, vert, input.model.interp_stencil, pool);
                InterpCentroidsToVerticesDouble( mesh.sxxd0, mesh.sxxd0_s, &mesh, &input.model );
                InterpCentroidsToVerticesDouble( mesh.szzd0, mesh.szzd0_s, &mesh, &input.model );
                InterpVerticesToCentroidsDouble( mesh.sxz0_n,  mesh.sxz0,  &mesh, &input.model );
                ShearModCompExpGrid( &mesh, &input.materials, &input.model, input.scaling );
            }
        }

        // Batch 3a/3b (cent/vert, stencil=interp): director vector (anisotropy only)
        if (input.model.anisotropy == 1 ) {
            if (pool && pool->interp_mode == 3) {
                // Batch 3a: cent
                P2MastahField flds_c[16]; int nfc = 0;
                flds_c[nfc++] = (P2MastahField){ NULL, mesh.d1_n,    mesh.BCp.type, -1, 0, 0, input.model.interp_stencil };
                flds_c[nfc++] = (P2MastahField){ NULL, mesh.d2_n,    mesh.BCp.type, -2, 0, 0, input.model.interp_stencil };
                flds_c[nfc++] = (P2MastahField){ NULL, mesh.angle_n, mesh.BCp.type, -3, 0, 0, input.model.interp_stencil };
                P2Mastah_Fused(&input.model, particles, &mesh, cent, input.model.interp_stencil, flds_c, nfc, pool);
                // Batch 3b: vert
                P2MastahField flds_v[16]; int nfv = 0;
                flds_v[nfv++] = (P2MastahField){ NULL, mesh.d1_s,    mesh.BCg.type, -1, 0, 0, input.model.interp_stencil };
                flds_v[nfv++] = (P2MastahField){ NULL, mesh.d2_s,    mesh.BCg.type, -2, 0, 0, input.model.interp_stencil };
                flds_v[nfv++] = (P2MastahField){ NULL, mesh.angle_s, mesh.BCg.type, -3, 0, 0, input.model.interp_stencil };
                P2Mastah_Fused(&input.model, particles, &mesh, vert, input.model.interp_stencil, flds_v, nfv, pool);
            } else {
                P2Mastah( &input.model, particles, NULL, &mesh, mesh.d1_n,    mesh.BCp.type, -1, 0, interp, cent, input.model.interp_stencil, pool);
                P2Mastah( &input.model, particles, NULL, &mesh, mesh.d2_n,    mesh.BCp.type, -2, 0, interp, cent, input.model.interp_stencil, pool);
                P2Mastah( &input.model, particles, NULL, &mesh, mesh.angle_n, mesh.BCp.type, -3, 0, interp, cent, input.model.interp_stencil, pool);
                P2Mastah( &input.model, particles, NULL, &mesh, mesh.d1_s,    mesh.BCg.type, -1, 0, interp, vert, input.model.interp_stencil, pool);
                P2Mastah( &input.model, particles, NULL, &mesh, mesh.d2_s,    mesh.BCg.type, -2, 0, interp, vert, input.model.interp_stencil, pool);
                P2Mastah( &input.model, particles, NULL, &mesh, mesh.angle_s, mesh.BCg.type, -3, 0, interp, vert, input.model.interp_stencil, pool);
            }
            FiniteStrainAspectRatio ( &mesh, input.scaling, input.model, &particles, &input.materials );
        }

        // Batch 4a (cent, stencil=interp): X0_n, noise_n, d0_n
        // Batch 4b (vert, stencil=interp): X0_s, noise_s
        if (pool && pool->interp_mode == 3) {
            P2MastahField flds_c[16]; int nfc = 0;
            flds_c[nfc++] = (P2MastahField){ particles.X,     mesh.X0_n,    mesh.BCp.type, 1, 0, 0, input.model.interp_stencil };
            flds_c[nfc++] = (P2MastahField){ particles.noise, mesh.noise_n, mesh.BCp.type, 1, 0, 0, input.model.interp_stencil };
            flds_c[nfc++] = (P2MastahField){ particles.d,     mesh.d0_n,    mesh.BCp.type, 1, 0, 0, input.model.interp_stencil };
            P2Mastah_Fused(&input.model, particles, &mesh, cent, input.model.interp_stencil, flds_c, nfc, pool);
            P2MastahField flds_v[16]; int nfv = 0;
            flds_v[nfv++] = (P2MastahField){ particles.X,     mesh.X0_s,    mesh.BCg.type, 1, 0, 0, input.model.interp_stencil };
            flds_v[nfv++] = (P2MastahField){ particles.noise, mesh.noise_s, mesh.BCg.type, 1, 0, 0, input.model.interp_stencil };
            P2Mastah_Fused(&input.model, particles, &mesh, vert, input.model.interp_stencil, flds_v, nfv, pool);
        } else {
            P2Mastah( &input.model, particles, particles.X,     &mesh, mesh.X0_n , mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, particles.X,     &mesh, mesh.X0_s , mesh.BCg.type,  1, 0, interp, vert, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, particles.noise, &mesh, mesh.noise_s, mesh.BCg.type,  1, 0, interp, vert, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, particles.noise, &mesh, mesh.noise_n, mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
            P2Mastah( &input.model, particles, particles.d,     &mesh, mesh.d0_n , mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);
        }
        // Interpolate Grain size
        ArrayEqualArray(  mesh.d_n,  mesh.d0_n, Ncx*Ncz );

        //-------------------------------------------------------------------------------------------------------------

        // Compute cohesion and friction angle on the grid
        CohesionFrictionDilationGrid( &mesh, &particles, input.materials, input.model, input.scaling );

        // Detect compressible cells
        if (input.model.compressible == 1 ) DetectCompressibleCells ( &mesh, &input.model );

        // Allocate and initialise solution and RHS vectors
        UpdateDensity( &mesh, &particles, &input.materials, &input.model, &input.scaling );

        // This somehow is the reason for instability: rho0 = f(rho_particles)
        // P2Mastah( &input.model, particles, particles.rho,     &mesh, mesh.rho0_n , mesh.BCp.type,  1, 0, interp, cent, input.model.interp_stencil, pool);

        // This "fixes" the bug ==> rhof = f(T0, P0, ...)
        ArrayEqualArray(  mesh.rho0_n,   mesh.rho_n, Ncx*Ncz );

        // Free surface - subgrid density correction
        if (input.model.free_surface == 1 ) { // TODO: include into UpdateDensity
            SurfaceDensityCorrection( &mesh, input.model, topo, input.scaling  );
        }

        // Lithostatic pressure
        ArrayEqualArray(  mesh.p_lith0,   mesh.p_lith, Ncx*Ncz );
        ComputeLithostaticPressure( &mesh, &input.model, input.materials.rho[0], input.scaling, 1 );

        // Update anisotropy factor (function of accumulated strain and phase)
        if ( input.model.anisotropy == 1 ) { double t_aniso0 = omp_get_wtime(); UpdateAnisoFactor( &mesh, &input.materials, &input.model, &input.scaling); dt_anisotropy += omp_get_wtime() - t_aniso0; }

        // Min/Max interpolated fields
        if (input.model.noisy == 1 ) {
            MinMaxArrayTag( mesh.d0_n,           input.scaling.L,      (mesh.Nx-1)*(mesh.Nz-1), "d0      ", mesh.BCp.type );
            MinMaxArrayTag( mesh.d_n,            input.scaling.L,      (mesh.Nx-1)*(mesh.Nz-1), "d       ", mesh.BCp.type );
            MinMaxArray(particles.sxxd,          input.scaling.S,      particles.Nb_part,       "sxxd p. "                );
            MinMaxArray(particles.T,             input.scaling.T,      particles.Nb_part,       "T p.    "                );
            MinMaxArray(particles.strain_pl_vol, input.scaling.E,      particles.Nb_part,       "Chi p.  "                );
            MinMaxArrayTag( mesh.p0_n,           input.scaling.S,      (mesh.Nx-1)*(mesh.Nz-1), "p0_n    ", mesh.BCp.type );
            MinMaxArrayTag( mesh.sxz0,           input.scaling.S,      (mesh.Nx)*(mesh.Nz),     "sxz0    ", mesh.BCg.type );
            MinMaxArrayTag( mesh.sxxd0,          input.scaling.S,      (mesh.Nx-1)*(mesh.Nz-1), "sxx0    ", mesh.BCp.type );
            MinMaxArrayTag( mesh.szzd0,          input.scaling.S,      (mesh.Nx-1)*(mesh.Nz-1), "szz0    ", mesh.BCp.type );
            MinMaxArrayTag( mesh.mu_s,           input.scaling.S,      (mesh.Nx)*(mesh.Nz),     "mu_s    ", mesh.BCg.type );
            MinMaxArrayTag( mesh.mu_n,           input.scaling.S,      (mesh.Nx-1)*(mesh.Nz-1), "mu_n    ", mesh.BCp.type );
            MinMaxArrayTag( mesh.C_s,            input.scaling.S,      (mesh.Nx)*(mesh.Nz),     "C_s     ", mesh.BCg.type );
            MinMaxArrayTag( mesh.C_n,            input.scaling.S,      (mesh.Nx-1)*(mesh.Nz-1), "C_n     ", mesh.BCp.type );
            MinMaxArrayTag( mesh.fric_s,         180.0/M_PI,           (mesh.Nx)*(mesh.Nz),     "fric_s  ", mesh.BCg.type );
            MinMaxArrayTag( mesh.fric_n,         180.0/M_PI,           (mesh.Nx-1)*(mesh.Nz-1), "fric_n  ", mesh.BCp.type );
            MinMaxArrayTag( mesh.dil_s,          180.0/M_PI,           (mesh.Nx)*(mesh.Nz),     "dil_s   ", mesh.BCg.type );
            MinMaxArrayTag( mesh.dil_n,          180.0/M_PI,           (mesh.Nx-1)*(mesh.Nz-1), "dil_n   ", mesh.BCp.type );
            MinMaxArrayTag( mesh.strain_s,       1.0,                  (mesh.Nx)*(mesh.Nz),     "strain_s", mesh.BCg.type );
            MinMaxArrayTag( mesh.strain_n,       1.0,                  (mesh.Nx-1)*(mesh.Nz-1), "strain_n", mesh.BCp.type );
            MinMaxArrayTag( mesh.bet_s,          1.0/ input.scaling.S, (mesh.Nx)*(mesh.Nz),     "beta_s  ", mesh.BCg.type );
            MinMaxArrayTag( mesh.bet_n,          1.0/ input.scaling.S, (mesh.Nx-1)*(mesh.Nz-1), "beta_n  ", mesh.BCp.type );
            MinMaxArrayTag( mesh.T0_n,           input.scaling.T,      (mesh.Nx-1)*(mesh.Nz-1), "T0      ", mesh.BCt.type );
            MinMaxArrayTag( mesh.T,              input.scaling.T,      (mesh.Nx-1)*(mesh.Nz-1), "T       ", mesh.BCt.type );
            MinMaxArrayTag( mesh.p_in,           input.scaling.S,      (mesh.Nx-1)*(mesh.Nz-1), "P       ", mesh.BCt.type );
            MinMaxArrayTag( mesh.rho_s,          input.scaling.rho,    (mesh.Nx)*(mesh.Nz),     "rho_s   ", mesh.BCg.type );
            MinMaxArrayTag( mesh.rho_n,          input.scaling.rho,    (mesh.Nx-1)*(mesh.Nz-1), "rho_n   ", mesh.BCp.type );
            MinMaxArrayTag( mesh.rho0_n,         input.scaling.rho,    (mesh.Nx-1)*(mesh.Nz-1), "rho0_n  ", mesh.BCp.type );
            MinMaxArrayTag( mesh.X0_s,           1.0,                  (mesh.Nx)*(mesh.Nz),     "X0_s    ", mesh.BCg.type );
            MinMaxArrayTag( mesh.X0_n,           1.0,                  (mesh.Nx-1)*(mesh.Nz-1), "X0_n    ", mesh.BCp.type );
            MinMaxArrayTag( mesh.phi0_n,         1.0,                  (mesh.Nx-1)*(mesh.Nz-1), "phi0_n  ", mesh.BCp.type );
            MinMaxArrayTag( mesh.phi_n,          1.0,                  (mesh.Nx-1)*(mesh.Nz-1), "phi_n   ", mesh.BCp.type );
            MinMaxArrayTag( mesh.divth0_n,       input.scaling.E,      (mesh.Nx-1)*(mesh.Nz-1), "divth0_n", mesh.BCp.type );

            // for (int p=0; p< input.model.Nb_phases; p++) {
            //     printf("Phase number %d:\n", p);
            //     MinMaxArrayTag( mesh.phase_perc_n[p],    1.0, (mesh.Nx-1)*(mesh.Nz-1), "ph_n      ", mesh.BCp.type );
            //     MinMaxArrayTag( mesh.phase_perc_s[p],    1.0, (mesh.Nx-0)*(mesh.Nz-0), "ph_s      ", mesh.BCg.type );
            // }

            if ( input.model.anisotropy == 1 ) {
                MinMaxArrayTag( mesh.FS_AR_n,  1.0,      (mesh.Nx-1)*(mesh.Nz-1), "FS_AR_n", mesh.BCp.type );
                MinMaxArrayTag( mesh.FS_AR_s,  1.0,      (mesh.Nx)*(mesh.Nz),     "FS_AR_s", mesh.BCg.type );
                MinMaxArrayTag( mesh.angle_n,  180/M_PI, (mesh.Nx-1)*(mesh.Nz-1), "angle_n", mesh.BCp.type );
                MinMaxArrayTag( mesh.angle_s,  180/M_PI, (mesh.Nx)*(mesh.Nz),     "angle_s", mesh.BCg.type );
                MinMaxArray(particles.nx,      1.0,      particles.Nb_part,       "nx     "                );
                MinMaxArray(particles.nz,      1.0,      particles.Nb_part,       "nz     "                );
            }
        }

        LOG_TIME("Particle interpolations I: %lf sec",  (omp_get_wtime() - t_omp) );
        dt_interp = omp_get_wtime() - t_omp_step;

        double dt_rheology_total = 0, dt_assembly_total = 0, dt_solve_total = 0;

        if (input.model.mechanical == 1 ) {

            double t_stokes_setup0 = omp_get_wtime();

            if (input.crazyConductivity) {
                for (int n = 0; n < input.crazyConductivity->nPhases; n++) {
                const int    phase           = input.crazyConductivity->phases[n];
                input.materials.k_eff[phase] = input.materials.k[phase];
                }
                LOG_INFO("Running with normal conductivity for the asthenosphere...");
            }
            // Allocate and initialise solution and RHS vectors
            RheologicalOperators( &mesh, &input.model, &input.materials, &input.scaling, 0, input.model.anisotropy );  // SURE?
            ApplyBC( &mesh, &input.model ); // SURE?
            SetBCs(*setup->SetBCs, &input, &mesh, &topo);

            // Reset fields and BC values if needed
            //        if ( input.model.pure_shear_ALE == 1 ) InitialiseSolutionFields( &mesh, &input.model );
            InitialiseSolutionFields( &mesh, &input.model );
            EvalNumberOfEquations( &mesh, &Stokes );
            if ( NeedJacobian ) EvalNumberOfEquations( &mesh, &Jacob  );
            SAlloc( &Stokes,  Stokes.neq );
            if ( NeedJacobian ) SAlloc(  &Jacob,   Jacob.neq );
            SAlloc( &StokesA, Stokes.neq_mom );
            SAlloc( &StokesB, Stokes.neq_mom );
            SAlloc( &StokesC, Stokes.neq_cont);
            SAlloc( &StokesD, Stokes.neq_cont );
            if ( NeedJacobian ) {
              SAlloc( &JacobA, Stokes.neq_mom );
              SAlloc( &JacobB, Stokes.neq_mom );
              SAlloc( &JacobC, Stokes.neq_cont);
              SAlloc( &JacobD, Stokes.neq_cont );
            }
            LOG_INFO("Linear systems allocated");
            LOG_INFO("neq_tot = %d, neq_mom = %d, neq_cont = %d", Stokes.neq, Stokes.neq_mom, Stokes.neq_cont);

            // Non-linear iteration cycle
            Nmodel.nit         = 0;
            input.model.nit    = 0;
            Nmodel.stagnated   = 0;
            int nstag          = 0;
            int IsJacobianUsed = 0;

            ArrayEqualArray( mesh.p_start,    mesh.p_in,      (mesh.Nx-1)*(mesh.Nz-1) );
            ArrayEqualArray( mesh.u_start,    mesh.u_in,      (mesh.Nx)  *(mesh.Nz+1) );
            ArrayEqualArray( mesh.v_start,    mesh.v_in,      (mesh.Nx+1)*(mesh.Nz)   );

            // Set up solver context
            cholmod_start( &CholmodSolver.c );
#if CHOLMOD_MAIN_VERSION >= 4
            CholmodSolver.c.nthreads_max = cholmod_nthreads;
#endif
            if ( Nmodel.nit==0 ) CholmodSolver.Analyze = 1;
            LOG_INFO("Run CHOLMOD analysis yes/no: %d", CholmodSolver.Analyze);
            int Nmax_picard = Nmodel.nit_max;
            int IsFirstNewtonStep;
            // If Picard 2 Newton is activated: force initial Newton step
            if ( IsNewtonStep == 1 && Nmodel.Picard2Newton == 1 ) {
              input.model.Newton = 0;
              IsNewtonStep       = 0;
              IsFirstNewtonStep  = 1;
            }

            // Set vector x = [u;p]
            InitialiseSolutionVector( &mesh, &Stokes, &input.model );

            dt_stokes_setup = omp_get_wtime() - t_stokes_setup0;
            LOG_TIME("Stokes setup: %.3f sec", dt_stokes_setup);

            //------------------------------------------------------------------------------------------------------------------------------//


            while ( Nmodel.nit <= Nmax_picard && nstag< input.model.max_num_stag) {

                mdoodz_log_set_iteration(Nmodel.nit);
                double t_phase, dt_rheology = 0, dt_assembly = 0, dt_solve_iter = 0;
                double t_iter_start = omp_get_wtime();

                if ( Nmodel.nit > 0 && Nmodel.Picard2Newton == 1 ) {
                    LOG_DBG("input.model.Newton = %d --- %d", input.model.Newton, Nmodel.rp_rel[Nmodel.nit-1] < Nmodel.Picard2Newton_tol);
                    if (Nmodel.rx_rel[Nmodel.nit-1] < Nmodel.Picard2Newton_tol || Nmodel.rz_rel[Nmodel.nit-1] < Nmodel.Picard2Newton_tol || Nmodel.rp_rel[Nmodel.nit-1] < Nmodel.Picard2Newton_tol || Nmodel.nit>= Nmodel.max_its_Pic) {
                        if ( IsFirstNewtonStep == 0 ) CholmodSolver.Analyze = 0;
                        if ( IsFirstNewtonStep == 1 ) {
                            cholmod_free_factor ( &CholmodSolver.Lfact, &CholmodSolver.c);
                            CholmodSolver.Analyze = 1;
                            IsFirstNewtonStep    = 0;
                        }
                        input.model.Newton = 1;
                        IsNewtonStep = 1;
                    }
                }
                // Limit number of PH iters: inexact solve 
                // input.model.max_its_PH = max_its_PH;
                // input.model.max_its_PH = (1 + Nmodel.nit > max_its_PH) ? max_its_PH : 1 + Nmodel.nit;

                // Determine whether Jacobian matrix should be assembled
                if (input.model.Newton == 1 || input.model.anisotropy == 1) IsJacobianUsed = 1;

                LOG_INFO("**********************************************");
                if ( IsNewtonStep == 1 ) {
                    LOG_INFO("*** Newton it. %02d of %02d (step = %05d) on %03d threads ***", Nmodel.nit, Nmodel.nit_max, input.model.step, num_threads);
                    Nmodel.LogIsNewtonStep[Nmodel.nit] = 1;
                }
                else {
                    LOG_INFO("*** Picard it. %02d of %02d (step = %05d) on %03d threads ***", Nmodel.nit, Nmodel.nit_max, input.model.step, num_threads);
                    Nmodel.LogIsNewtonStep[Nmodel.nit] = 0;
                }
                LOG_INFO("**********************************************");

                // Update non-linear rheology
                t_phase = omp_get_wtime();
                UpdateNonLinearity( &mesh, &particles, &topo_chain, &topo, input.materials, &input.model, &Nmodel, input.scaling, 0, 0 );
                dt_rheology = omp_get_wtime() - t_phase;

                if (input.model.noisy == 1 ) {
                    MinMaxArrayTag( mesh.T, input.scaling.T,            (mesh.Nx-1)*(mesh.Nz-1), "T         ", mesh.BCt.type );
                    MinMaxArrayTag( mesh.p0_n, input.scaling.S,         (mesh.Nx-1)*(mesh.Nz-1), "P old     ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.p_in, input.scaling.S,         (mesh.Nx-1)*(mesh.Nz-1), "P         ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.div_u, input.scaling.E,        (mesh.Nx-1)*(mesh.Nz-1), "div       ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.div_u_pl, input.scaling.E,     (mesh.Nx-1)*(mesh.Nz-1), "div_pl    ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.exxd, input.scaling.E,         (mesh.Nx-1)*(mesh.Nz-1), "exxd      ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.ezzd, input.scaling.E,         (mesh.Nx-1)*(mesh.Nz-1), "ezzd      ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.exz, input.scaling.E,          (mesh.Nx  )*(mesh.Nz  ), "exz       ", mesh.BCg.type );
                    MinMaxArrayTag( mesh.sxxd, input.scaling.S,         (mesh.Nx-1)*(mesh.Nz-1), "sxxd      ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.szzd, input.scaling.S,         (mesh.Nx-1)*(mesh.Nz-1), "szzd      ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.sxz, input.scaling.S,          (mesh.Nx  )*(mesh.Nz  ), "sxz       ", mesh.BCg.type );
                    MinMaxArrayTag( mesh.eta_s, input.scaling.eta,      (mesh.Nx  )*(mesh.Nz  ), "eta_s     ", mesh.BCg.type );
                    MinMaxArrayTag( mesh.eta_n, input.scaling.eta,      (mesh.Nx-1)*(mesh.Nz-1), "eta_n     ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.eta_phys_s, input.scaling.eta, (mesh.Nx  )*(mesh.Nz  ), "eta_phys_s", mesh.BCg.type );
                    MinMaxArrayTag( mesh.eta_phys_n, input.scaling.eta, (mesh.Nx-1)*(mesh.Nz-1), "eta_phys_n", mesh.BCp.type );
                    MinMaxArrayTag( mesh.rho_s, input.scaling.rho,      (mesh.Nx  )*(mesh.Nz  ), "rho_s     ", mesh.BCg.type );
                    MinMaxArrayTag( mesh.rho_n, input.scaling.rho,      (mesh.Nx-1)*(mesh.Nz-1), "rho_n     ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.rho0_n, input.scaling.rho,     (mesh.Nx-1)*(mesh.Nz-1), "rho0_n    ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.d_n, input.scaling.L,          (mesh.Nx-1)*(mesh.Nz-1), "d         ", mesh.BCp.type );
                    MinMaxArrayTag( mesh.X_s, 1.0,                      (mesh.Nx  )*(mesh.Nz  ), "X_s       ", mesh.BCg.type );
                    MinMaxArrayTag( mesh.X_n, 1.0,                      (mesh.Nx-1)*(mesh.Nz-1), "X_n       ", mesh.BCp.type );
                    if (input.model.anisotropy==1) {
                        MinMaxArrayTag( mesh.FS_AR_n,  1.0,        (mesh.Nx-1)*(mesh.Nz-1), "FS_AR_n   ", mesh.BCp.type );
                        MinMaxArrayTag( mesh.FS_AR_s,  1.0,        (mesh.Nx  )*(mesh.Nz  ), "FS_AR_s   ", mesh.BCg.type );
                        MinMaxArrayTag( mesh.aniso_factor_n,  1.0, (mesh.Nx-1)*(mesh.Nz-1), "ani_fac_n ", mesh.BCp.type );
                        MinMaxArrayTag( mesh.aniso_factor_s,  1.0, (mesh.Nx  )*(mesh.Nz  ), "ani_fac_s ", mesh.BCg.type );
                    }
                }


                // UpdateDensity( &mesh, &particles, &input.materials, &input.model, &input.scaling );
                // MinMaxArrayTag( mesh.rho_n, input.scaling.rho,       (mesh.Nx-1)*(mesh.Nz-1), "rho_n     ", mesh.BCp.type );
                // if (input.model.step>2) exit(1);

                if (input.model.writer_debug == 1 ) {
                    WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, "Output_BeforeSolve", input.materials, input.scaling );
                    WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, "Particles_BeforeSolve", input.materials, input.scaling );
                }

                // Build discrete system of equations - Linearised Picard without Newton linearisation nor anisotropic contributions
                t_phase = omp_get_wtime();
                int kill_aniso = 0, kill_Newton = 0;
                RheologicalOperators( &mesh, &input.model, &input.materials, &input.scaling, kill_Newton, kill_aniso );
                BuildStokesOperatorDecoupled  ( &mesh, input.model, 0, mesh.p_corr, mesh.p_in, mesh.u_in, mesh.v_in, &Stokes, &StokesA, &StokesB, &StokesC, &StokesD, 1 );

                // Rheological operators including physical contributions from anisotropy
                RheologicalOperators( &mesh, &input.model, &input.materials, &input.scaling, 0, input.model.anisotropy );

                // Build discrete system of equations - Jacobian (do it also for densification since drhodp is needed)
                if ( (IsFullNewton  == 1 && Nmodel.nit > 0) || input.model.density_variations == 1  ) RheologicalOperators( &mesh, &input.model, &input.materials, &input.scaling, 1, input.model.anisotropy );
                if ( IsJacobianUsed == 1 ) BuildJacobianOperatorDecoupled( &mesh, input.model, 0, mesh.p_corr, mesh.p_in, mesh.u_in, mesh.v_in,  &Jacob,  &JacobA,  &JacobB,  &JacobC,   &JacobD, 1 );
                dt_assembly = omp_get_wtime() - t_phase;
                
                // Diagonal input.scaling
                if ( input.model.diag_scaling ) {
                    if (input.model.Newton          == 0 )  ExtractDiagonalScale( &StokesA, &StokesB, &StokesC, &StokesD );
                    if (input.model.Newton          == 1 )  ExtractDiagonalScale( &JacobA,  &JacobB,  &JacobC,   &JacobD );
                    if (input.model.Newton          == 1 )  ArrayEqualArray(StokesA.d, JacobA.d, StokesA.neq);
                    if (input.model.Newton          == 1 )  ArrayEqualArray(StokesC.d, JacobC.d, StokesC.neq);
                    ScaleMatrix( &StokesA, &StokesB, &StokesC, &StokesD );
                }

                // Needs to be done after matrix assembly since diagonal input.scaling is used in there
                LOG_INFO("---- Non-linear residual ----");
                RheologicalOperators( &mesh, &input.model, &input.materials, &input.scaling, 0, input.model.anisotropy );
                EvaluateStokesResidualDecoupled( &Stokes, &StokesA, &StokesB, &StokesC, &StokesD, &Nmodel, &mesh, input.model, input.scaling, 0 );
                LOG_INFO("---- Non-linear residual ----");

                if (input.model.Newton == 1 && input.model.anisotropy == 0 ) {
                    ArrayEqualArray( JacobA.F, StokesA.F,  StokesA.neq );
                    ArrayEqualArray( JacobC.F, StokesC.F,  StokesC.neq );
                }
                if (input.model.Newton == 1 && input.model.diag_scaling ) ScaleMatrix( &JacobA,  &JacobB,  &JacobC,  &JacobD  );

                // Store residuals
                Nmodel.resx_f = Nmodel.resx; Nmodel.rx_abs[Nmodel.nit] = Nmodel.resx; Nmodel.rx_rel[Nmodel.nit] = Nmodel.resx/Nmodel.resx0;
                Nmodel.resz_f = Nmodel.resz; Nmodel.rz_abs[Nmodel.nit] = Nmodel.resz; Nmodel.rz_rel[Nmodel.nit] = Nmodel.resz/Nmodel.resz0;
                Nmodel.resp_f = Nmodel.resp; Nmodel.rp_abs[Nmodel.nit] = Nmodel.resp; Nmodel.rp_rel[Nmodel.nit] = Nmodel.resp/Nmodel.resp0;

                if (input.model.writer_debug == 1 ) WriteResiduals( mesh, input.model, Nmodel, input.scaling );

                // if pass --> clear matrix break
                if ( (Nmodel.resx < Nmodel.nonlin_abs_mom || Nmodel.resx/Nmodel.resx0 < Nmodel.nonlin_rel_mom) && (Nmodel.resz < Nmodel.nonlin_abs_mom || Nmodel.resz/Nmodel.resz0 < Nmodel.nonlin_rel_mom) && (Nmodel.resp < Nmodel.nonlin_abs_div || Nmodel.resp/Nmodel.resp0 < Nmodel.nonlin_rel_div) ) {
                    LOG_INFO("Non-linear solver converged to nonlin_abs_mom = %2.2e nonlin_abs_div = %2.2e nonlin_rel_mom = %2.2e nonlin_rel_div = %2.2e", Nmodel.nonlin_abs_mom, Nmodel.nonlin_abs_div, Nmodel.nonlin_rel_mom, Nmodel.nonlin_rel_div);
                    LOG_TIME("Iteration %02d: rheology=%.3f assembly=%.3f overhead=%.3f (converged, no solve)", Nmodel.nit, dt_rheology, dt_assembly, (omp_get_wtime() - t_iter_start) - dt_rheology - dt_assembly);
                    dt_rheology_total += dt_rheology;
                    dt_assembly_total += dt_assembly;
                    { double dt_iter_total = omp_get_wtime() - t_iter_start;
                    dt_nl_overhead += dt_iter_total - dt_rheology - dt_assembly; }
                    FreeSparseSystems( IsJacobianUsed, 1, &Stokes, &StokesA, &StokesB, &StokesC, &StokesD, &JacobA, &JacobB, &JacobC, &JacobD );
                    break;
                }

                // Direct-iterative solve
                t_phase = omp_get_wtime();
                t_omp = (double)omp_get_wtime();
                if ( IsJacobianUsed==1 ) SolveStokesDefectDecoupled( &StokesA, &StokesB, &StokesC, &StokesD, &Stokes, &CholmodSolver, &Nmodel, &mesh, &input.model, &particles, &topo_chain, &topo, input.materials, input.scaling,  &JacobA,  &JacobB,  &JacobC );
                else                     SolveStokesDefectDecoupled( &StokesA, &StokesB, &StokesC, &StokesD, &Stokes, &CholmodSolver, &Nmodel, &mesh, &input.model, &particles, &topo_chain, &topo, input.materials, input.scaling, &StokesA, &StokesB, &StokesC );
                dt_solve_iter = omp_get_wtime() - t_phase;

                if ( Nmodel.stagnated == 1 && input.model.safe_mode <= 0 ) {
                    LOG_WARN("Non-linear solver stagnated to res_u = %2.2e res_z = %2.2e", Nmodel.resx_f, Nmodel.resz_f);
                    LOG_WARN("You may want to try setting line_search_min > 0.0. Good luck good man!");
                    FreeSparseSystems( IsJacobianUsed, 1, &Stokes, &StokesA, &StokesB, &StokesC, &StokesD, &JacobA, &JacobB, &JacobC, &JacobD );
                    break;
                }
                
                // Check for stagnation and apply safety restrictions is requested and required
                if ( Nmodel.stagnated == 1 && input.model.elastic == 1 && input.model.safe_mode == 1 ) {
                    LOG_WARN("Non-linear solver stagnated (nonlin_abs_mom = %2.2e nonlin_abs_div = %2.2e)", Nmodel.nonlin_abs_mom, Nmodel.nonlin_abs_div);
                    LOG_WARN("Non-linear solver stagnated (nonlin_rel_mom = %2.2e nonlin_rel_div = %2.2e)", Nmodel.nonlin_rel_mom, Nmodel.nonlin_rel_div);
                    LOG_WARN("Reducing the timestep, and restart the iterations cycle...");
                    LOG_INFO("Before reduction: input.model.dt =, %2.2e", input.model.dt* input.scaling.t);
                    // ----------------------
                    input.model.dt /= input.model.safe_dt_div;
                    LOG_INFO("Timestep divided by %2.2f => NEW CURRENT input.model.dt =, %2.2e", input.model.safe_dt_div, input.model.dt* input.scaling.t);
                    Nmodel.stagnated = 0;
                    // ----------------------
                    Nmodel.nit = -1;
                    LOG_INFO("Restart solutions");
                    ArrayEqualArray( mesh.p_in, mesh.p_start,  (mesh.Nx-1)*(mesh.Nz-1) );
                    ArrayEqualArray( mesh.u_in, mesh.u_start,  (mesh.Nx)  *(mesh.Nz+1) );
                    ArrayEqualArray( mesh.v_in, mesh.v_start,  (mesh.Nx+1)*(mesh.Nz)   );
                    nstag++;
                    //-----------------------
                    LOG_INFO("nstag value = %02d - max_num_stag = %02d", nstag, input.model.max_num_stag);
                    if (nstag== input.model.max_num_stag) {
                        LOG_ERR("CheckDoudzOut!!");
                        exit(0);
                    //-----------------------
                    }
                }
                FreeSparseSystems( IsJacobianUsed, 1, &Stokes, &StokesA, &StokesB, &StokesC, &StokesD, &JacobA, &JacobB, &JacobC, &JacobD );
                { double dt_iter_total = omp_get_wtime() - t_iter_start;
                dt_nl_overhead += dt_iter_total - dt_rheology - dt_assembly - dt_solve_iter; }
                LOG_TIME("Iteration %02d: rheology=%.3f assembly=%.3f solve=%.3f overhead=%.3f sec", Nmodel.nit, dt_rheology, dt_assembly, dt_solve_iter, (omp_get_wtime() - t_iter_start) - dt_rheology - dt_assembly - dt_solve_iter);
                dt_rheology_total += dt_rheology;
                dt_assembly_total += dt_assembly;
                dt_solve_total += dt_solve_iter;
                Nmodel.nit++;
                input.model.nit = Nmodel.nit;
            }

            mdoodz_log_clear_iteration();

            t_post_solve0 = omp_get_wtime();

            // Clean solver context
            if ( Nmodel.nit>0 ) {
                LOG_INFO("Cleaning up Cholesky factors --- nit = %02d",  Nmodel.nit);
                cholmod_free_factor ( &CholmodSolver.Lfact, &CholmodSolver.c);
                cholmod_finish( &CholmodSolver.c );
            }

            // Update rheology
            UpdateNonLinearity( &mesh, &particles, &topo_chain, &topo, input.materials, &input.model, &Nmodel, input.scaling, 0, 1 );
            ArrayEqualArray( mesh.p_in, mesh.p_corr, (mesh.Nx-1)*(mesh.Nz-1) ); // make sure corrected pressure is used

            // Min/Max velocities
            MinMaxArray( mesh.u_in, input.scaling.V, (mesh.Nx)*(mesh.Nz+1),   "Vx grid" );
            MinMaxArray( mesh.v_in, input.scaling.V, (mesh.Nx+1)*(mesh.Nz),   "Vz grid" );
            MinMaxArray( mesh.p_in, input.scaling.S, (mesh.Nx-1)*(mesh.Nz-1), "      P" );
            MinMaxArray( mesh.div_u, input.scaling.E, (mesh.Nx-1)*(mesh.Nz-1), " div(V)" );

            LOG_INFO("--------------------------------------------------------------");
            int i, nit;
            if (Nmodel.nit>=Nmodel.nit_max)  nit = Nmodel.nit_max;
            if (Nmodel.nit< Nmodel.nit_max)  nit = Nmodel.nit;
            if (Nmodel.Picard2Newton == 1 )  LOG_INFO("Picard 2 Newton is activated with condition: %2.2e", Nmodel.Picard2Newton_tol);
            for (i=0; i<=nit; i++) {
                if (Nmodel.LogIsNewtonStep[i] == 1) LOG_INFO("New. it. %02d: abs: |Fx| = %2.2e - |Fz| = %2.2e - |Fp| = %2.2e --- rel: |Fx| = %2.2e - |Fz| = %2.2e - |Fp| = %2.2e", i, Nmodel.rx_abs[i], Nmodel.rz_abs[i], Nmodel.rp_abs[i], Nmodel.rx_rel[i], Nmodel.rz_rel[i], Nmodel.rp_rel[i]);
                else                                LOG_INFO("Pic. it. %02d: abs: |Fx| = %2.2e - |Fz| = %2.2e - |Fp| = %2.2e --- rel: |Fx| = %2.2e - |Fz| = %2.2e - |Fp| = %2.2e", i, Nmodel.rx_abs[i], Nmodel.rz_abs[i], Nmodel.rp_abs[i], Nmodel.rx_rel[i], Nmodel.rz_rel[i], Nmodel.rp_rel[i]);
                if (i == Nmodel.nit_max && input.model.safe_mode == 1) {
                    LOG_WARN("Exit: Max iteration reached: Nmodel.nit_max = %02d! Check what you wanna do now...",Nmodel.nit_max);
                    if ( (Nmodel.resx < Nmodel.nonlin_abs_mom) && (Nmodel.resz < Nmodel.nonlin_abs_mom) && (Nmodel.resp < Nmodel.nonlin_abs_div) ) {}
                    else exit(1);
                }
            }
            LOG_INFO("--------------------------------------------------------------");

            // plot residuals
            if (input.model.gnuplot_log_res == 1 ) { // && input.model.step % writer_step == 0

                LOG_DBG("DOING GNU PLOTTING!");

                int NumCommands = 3;
                char *GNUplotCommands[] = {"set title \"Non-linear residuals\"", "set style line 1 lc rgb '#0060ad' lt 1 lw 2 pt 7 pi -1 ps 1.5", "set pointintervalbox 3"};
                for (i=0; i<NumCommands; i++) fprintf(GNUplotPipe, "%s \n", GNUplotCommands[i]); //Send commands to gnuplot one by one.

                fprintf(GNUplotPipe, "plot '-' with linespoints linestyle 1\n");
                for (i=0; i< Nmodel.nit+1; i++) {
                    fprintf(GNUplotPipe, "%lf %lf \n", (double)i, log10(Nmodel.rx_rel[i])); //Write the data to a temporary file
                }
                fprintf(GNUplotPipe, "e\n");
                fflush(GNUplotPipe);
            }

        }

        if (t_post_solve0 == 0) t_post_solve0 = omp_get_wtime();

        //------------------------------------------------------------------------------------------------------------------------------//

        // THIS IS ACTIVATED JUST FOR TOPO.VX IN OUTPUT FILE --- Free surface - interpolate velocity components on the free surface
        if (input.model.free_surface == 1 ) {
            SurfaceVelocity( &mesh, input.model, &topo, &topo_chain, input.scaling );
            MinMaxArray( topo_chain.Vx, input.scaling.V, topo_chain.Nb_part,       "Vx surf." );
            MinMaxArray( topo_chain.Vz, input.scaling.V, topo_chain.Nb_part,       "Vz surf." );
            MinMaxArray( topo_chain_ini.Vx, input.scaling.V, topo_chain_ini.Nb_part,   "Vx surf. ini." );
            MinMaxArray( topo_chain_ini.Vz, input.scaling.V, topo_chain_ini.Nb_part,   "Vz surf. ini." );
        }
        // THIS IS ACTIVATED JUST FOR TOPO.VX IN OUTPUT FILE

        // Update stresses on markers
        UpdateParticleStress(  &mesh, &particles, &input.model, &input.materials, &input.scaling );

        // Update pressure on markers
        UpdateParticlePressure( &mesh, input.scaling, input.model, &particles, &input.materials );

        // Grain size evolution
        { double t_gse0 = omp_get_wtime();
        UpdateParticleGrainSize( &mesh, input.scaling, input.model, &particles, &input.materials );
        dt_gse += omp_get_wtime() - t_gse0; }

        if (input.model.noisy == 1 ) {
            MinMaxArrayTag( mesh.d0_n   , input.scaling.L, (mesh.Nx-1)*(mesh.Nz-1), "d0", mesh.BCp.type );
            MinMaxArrayTag( mesh.d_n    , input.scaling.L, (mesh.Nx-1)*(mesh.Nz-1), "d ", mesh.BCp.type );
            MinMaxArrayPart( particles.d, input.scaling.L, particles.Nb_part, "d on markers", particles.phase ) ;
        }

        if (input.model.melting == 1 ) {
            double t_melt0 = omp_get_wtime();
            MeltFractionGrid( &mesh, &particles, &input.materials, &input.model, &input.scaling );
            UpdateAlphaCp( &mesh, &particles, &input.materials, &input.model, &input.scaling );
            dt_melting += omp_get_wtime() - t_melt0;
            MinMaxArrayTag( mesh.Cp,         input.scaling.Cp,             (mesh.Nx-1)*(mesh.Nz-1), "Cp     ", mesh.BCp.type );
            MinMaxArrayTag( mesh.alp,    1.0/input.scaling.T,              (mesh.Nx-1)*(mesh.Nz-1), "alp     ", mesh.BCp.type );
        }

        // Update phi on the particles
        UpdateParticlePhi( &mesh, input.scaling, input.model, &particles, &input.materials );

        //------------------------------------------------------------------------------------------------------------------------------//

        // Apply BC's prior to thermal solve
        // SetBCs(*setup->SetBCs, &input, &mesh);

        if (input.model.thermal == 1 ) {

            LOG_INFO("*************************************");
            LOG_INFO("*********** Thermal solver **********");
            LOG_INFO("*************************************");
            
            t_omp = (double)omp_get_wtime();

            // Matrix assembly and direct solve
            EnergyDirectSolve( &mesh, input.model,  mesh.rhs_t, &particles, input.model.dt, input.model.shear_heating, input.model.adiab_heating, input.scaling, 1, &ThermalSolver );
            MinMaxArray(particles.T, input.scaling.T, particles.Nb_part, "T part. before UpdateParticleEnergy");
            dt_thermal = omp_get_wtime() - t_omp;
            LOG_TIME("Thermal solver: %lf sec", dt_thermal);
        }

        // Update energy on particles
        UpdateParticleEnergy( &mesh, input.scaling, input.model, &particles, &input.materials );

        // Dissipative work-rate
        UpdateParticleWdiss( &mesh, input.scaling, input.model, &particles, &input.materials ); 
        UpdateParticleEiiPwl( &mesh, input.scaling, input.model, &particles, &input.materials );

        if (input.model.anisotropy == 1){
            // Damaged volume 
            UpdateParticleVdam( &mesh, input.scaling, input.model, &particles, &input.materials ); 
        }


        // Grain size evolution
        { double t_gse0 = omp_get_wtime();
        UpdateParticleGrainSize( &mesh, input.scaling, input.model, &particles, &input.materials );
        dt_gse += omp_get_wtime() - t_gse0; }

        if (input.model.noisy == 1 ) {
            MinMaxArrayTag( mesh.d0_n   , input.scaling.L, (mesh.Nx-1)*(mesh.Nz-1), "d0", mesh.BCp.type );
            MinMaxArrayTag( mesh.d_n    , input.scaling.L, (mesh.Nx-1)*(mesh.Nz-1), "d ", mesh.BCp.type );
            MinMaxArrayPart( particles.d, input.scaling.L, particles.Nb_part, "d on markers", particles.phase ) ;
        }

        if (input.model.melting == 1 ) {
            double t_melt0 = omp_get_wtime();
            MeltFractionGrid( &mesh, &particles, &input.materials, &input.model, &input.scaling );
            UpdateDensity( &mesh, &particles, &input.materials, &input.model, &input.scaling );
            dt_melting += omp_get_wtime() - t_melt0;
        }

        //--------------------------------------------------------------------------------------------------------------------------------//

        if (input.model.chemical_production==1 || input.model.chemical_diffusion == 1) { 
            LOG_INFO("*************************************");
            LOG_INFO("********** Chemical solver **********");
            LOG_INFO("*************************************");
        }

        if (input.model.chemical_production == 1)  {
            if (input.model.anisotropy==0) NonNewtonianViscosityGrid(      &mesh, &input.materials, &input.model, Nmodel, &input.scaling, 0 );
            if (input.model.anisotropy==1) { double t_aniso0 = omp_get_wtime(); NonNewtonianViscosityGridAniso( &mesh, &input.materials, &input.model, Nmodel, &input.scaling, 0 ); dt_anisotropy += omp_get_wtime() - t_aniso0; }
            MinMaxArrayTag( mesh.X_s, 1.0, (mesh.Nx)*(mesh.Nz),     "X_s     ", mesh.BCg.type );
            MinMaxArrayTag( mesh.X_n, 1.0, (mesh.Nx-1)*(mesh.Nz-1), "X_n     ", mesh.BCp.type );
        }

        if (input.model.chemical_diffusion == 1)  {
            P2Mastah ( &input.model, particles, input.materials.k_chem, &mesh, mesh.kc_x, mesh.BCu.type,  0, 0, interp, vxnodes, input.model.interp_stencil, pool);
            P2Mastah ( &input.model, particles, input.materials.k_chem, &mesh, mesh.kc_z, mesh.BCv.type,  0, 0, interp, vznodes, input.model.interp_stencil, pool);
            ChemicalDirectSolve( &mesh, input.model, &particles, &input.materials, input.model.dt, input.scaling );
        }
     
        UpdateParticleX( &mesh, input.scaling, input.model, &particles, &input.materials );

        //--------------------------------------------------------------------------------------------------------------------------------//

        // Density on particles
        UpdateDensity( &mesh, &particles, &input.materials, &input.model, &input.scaling );
        UpdateParticleDensity( &mesh, input.scaling, input.model, &particles, &input.materials );

        // Explicit mass source terms
        if (input.model.compressible == 1) {
            MassSourceTerm( &mesh, &particles, &input.materials, &input.model, &input.scaling );
            UpdateParticleDivThermal( &mesh, input.scaling, input.model, &particles, &input.materials ); 
            MinMaxArrayTag( mesh.divth_n,  input.scaling.E, (mesh.Nx-1)*(mesh.Nz-1), "divth_n", mesh.BCp.type );
        }

        //--------------------------------------------------------------------------------------------------------------------------------//

        // Update maximum pressure and temperature on markers
        if (input.model.track_T_P_x_z == 1) UpdateMaxPT(input.scaling, input.model, &particles );

        ComputeMeanQuantitesForTimeSeries( &mesh );
        LogTimeSeries( &mesh, input.model, input.scaling );

        //------------------------------------------------------------------------------------------------------------------------------//

        // Update accumulated strain
        AccumulatedStrainII( &mesh, input.scaling, input.model, &particles,  mesh.xc_coord,  mesh.zc_coord, mesh.Nx-1, mesh.Nz-1, mesh.BCp.type );


        int error=0;

        if (input.model.advection == 1 ) {

            LOG_INFO("*************************************");
            LOG_INFO("************** Advection ************");
            LOG_INFO("*************************************");

            t_omp = (double)omp_get_wtime();
            double dt_solve = input.model.dt;
            int    nsub=1.0, isub;
            double dt_sub;
            EvaluateCourantCriterion( mesh.u_in, mesh.v_in, &input.model, input.scaling, &mesh, 0 );

            if (input.model.dt < 0.95*dt_solve ) { // if dt advection is lower than dt used for thermo-mechanical solve then split dt
                nsub   = ceil(dt_solve/ input.model.dt);
                dt_sub = dt_solve / nsub;
                LOG_INFO("dt advection = %2.9e --- dt_solve = %2.9e", input.model.dt* input.scaling.t, dt_solve* input.scaling.t);
                LOG_INFO("dt is %lf larger than dt_solve: need %d substeps of %2.2e s", dt_solve/ input.model.dt, nsub , dt_sub* input.scaling.t);
                LOG_INFO("So: nsub*dt_sub = %2.2e for dt_solve = %2.2e", nsub*dt_sub* input.scaling.t, dt_solve* input.scaling.t);
                input.model.dt = dt_sub;
            }
            else {
                nsub     = 1; // if dt advection is larger than dt used for thermo-mechanical solve then, forget it, and set dt to dt_solve
                input.model.dt = dt_solve;
            }

            // if (nsub>5) error = 1;

            // Loop on substeps
            for (isub=0; isub<nsub; isub++) {

                LOG_INFO("************** Advection step %03d of %03d: dtsub = %2.2e **************", isub, nsub, input.model.dt* input.scaling.t);

                // Advect domain boundaries
                if (input.model.pure_shear_ALE > 0 ) {
                    PureShearALE( &input.model, &mesh, &topo_chain, input.scaling );
                }

                if (input.model.free_surface == 1 ) {
                    double t_fs0 = omp_get_wtime();
                    // Advect free surface with RK2
                    RogerGuntherII( &topo_chain, input.model, mesh, 1, input.scaling );
                    RogerGuntherII( &topo_chain_ini, input.model, mesh, 1, input.scaling );
                    dt_free_surface += omp_get_wtime() - t_fs0;
                }

                // Correction for particle inflow 0
                if (input.model.pure_shear_ALE == -1 && input.model.periodic_x == 0) ParticleInflowCheck( &particles, &mesh,  &input, topo, 0, *setup->SetParticles );

                // Advect fluid particles
                RogerGuntherII( &particles, input.model, mesh, 1, input.scaling );

                // WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, BaseOutputFileName, input.materials, input.scaling );
                // WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, BaseParticleFileName, input.materials, input.scaling );

                // Correction for particle inflow 1
                if (input.model.pure_shear_ALE == -1 && input.model.periodic_x == 0) ParticleInflowCheck( &particles, &mesh,  &input, topo, 1, *setup->SetParticles );

                // Update deformation gradient tensor components
                if (input.model.finite_strain == 1 ) DeformationGradient( mesh, input.scaling, input.model, input.materials, &particles );

                if (input.model.writer_debug == 1 ) {
                    WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, "Output_BeforeSurfRemesh", input.materials, input.scaling );
                    WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, "Particles_BeforeSurfRemesh", input.materials, input.scaling );
                }

                if (input.model.free_surface == 1 ) {
                    double t_fs0 = omp_get_wtime();

                    // Get current topography
                    InterpTopoPart2Grid(  &topo,     &topo_chain,     input.model, mesh, input.scaling, mesh.xg_coord, 0 );
                    InterpTopoPart2Grid(  &topo_ini, &topo_chain_ini, input.model, mesh, input.scaling, mesh.xg_coord, 0 );
                    MarkerChainPolyFit( &topo,     &topo_chain,     input.model, mesh );
                    MarkerChainPolyFit( &topo_ini, &topo_chain_ini, input.model, mesh );

                    // Remesh free surface I
                    RemeshMarkerChain( &topo_chain,     &topo, input.model, input.scaling, &mesh, 1 );
                    RemeshMarkerChain( &topo_chain_ini, &topo_ini, input.model, input.scaling, &mesh, 1 );

                    // Project topography on vertices
                    InterpTopoPart2Grid( &topo,     &topo_chain, input.model, mesh, input.scaling, mesh.xg_coord, 0 );
                    InterpTopoPart2Grid( &topo_ini, &topo_chain_ini, input.model, mesh, input.scaling, mesh.xg_coord, 0 );

                    if ( input.model.writer_debug == 1 ) {
                        WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, "Output_AfterSurfRemesh", input.materials, input.scaling );
                        WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, "Particles_AfterSurfRemesh", input.materials, input.scaling );
                    }

                    // Diffuse topography
                    if ( input.model.surface_processes >= 1 )  DiffuseAlongTopography( &mesh, input.model, input.scaling, topo.height, topo.height, mesh.Nx, 0.0, input.model.dt );

                    // Marker chain polynomial fit
                    MarkerChainPolyFit( &topo,     &topo_chain, input.model, mesh );
                    CorrectTopoIni( &particles, input.materials, &topo_chain_ini, &topo, input.model, input.scaling, &mesh);
                    MarkerChainPolyFit( &topo_ini, &topo_chain_ini, input.model, mesh );

                    if ( input.model.zero_mean_topo == 1 ) KeepZeroMeanTopo( &input.model, &topo, &topo_chain );

                    // Sedimentation
                    if ( input.model.surface_processes == 2 ) {
                        AddPartSed( &particles, input.materials, &topo_chain, &topo, input.model, input.scaling, &mesh);
                        if ( input.model.reseed_mode == 0 ) CountPartCell_OLD( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );
                        if ( input.model.reseed_mode == 1 ) CountPartCell( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );
                        if ( input.model.reseed_mode == 2 ) CountPartCell_v2( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );
                    }

                    if ( input.model.writer_debug == 1 ) {
                        WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, "Outputx", input.materials, input.scaling );
                        WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, "Particlesx", input.materials, input.scaling );
                    }

                    // Remesh free surface II
                    RemeshMarkerChain( &topo_chain,     &topo, input.model, input.scaling, &mesh, 2 );
                    RemeshMarkerChain( &topo_chain_ini, &topo_ini, input.model, input.scaling, &mesh, 2 );
                    CorrectTopoIni( &particles, input.materials, &topo_chain_ini, &topo, input.model, input.scaling, &mesh);
                    MarkerChainPolyFit( &topo_ini, &topo_chain_ini, input.model, mesh );

                    // Remove particles that are above the surface
                    CleanUpSurfaceParticles( &particles, &mesh, topo, input.scaling );

                    // Call cell flagging routine for free surface calculations
                    CellFlagging( &mesh, input.model, topo, input.scaling );
                    dt_free_surface += omp_get_wtime() - t_fs0;
                }

                LOG_TIME("Advection solver: %lf sec", (omp_get_wtime() - t_omp) );
                dt_advection += omp_get_wtime() - t_omp;

#ifdef _HDF5_
                if ( input.model.writer_debug == 1 ) {
                    WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, "Outputxx", input.materials, input.scaling );
                    WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, "Particlesxx", input.materials, input.scaling );
                }
#endif

                LOG_INFO("*************************************");
                LOG_INFO("************** Reseeding ************");
                LOG_INFO("*************************************");

                // WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, "Output", input.materials, input.scaling );
                // WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, "Particles", input.materials, input.scaling );

                // Count the number of particle per cell
                t_omp = (double)omp_get_wtime();
                int NumPartOld  = particles.Nb_part;
                // Reseed
                if ( input.model.reseed_markers == 1 ) {
                    if ( input.model.reseed_mode == 0 ) CountPartCell_OLD( &particles, &mesh, input.model, topo, topo_ini, 1, input.scaling, pool );
                    if ( input.model.reseed_mode == 1 ) CountPartCell( &particles, &mesh, input.model, topo, topo_ini, 1, input.scaling, pool );
                    if ( input.model.reseed_mode == 2 ) CountPartCell_v2( &particles, &mesh, input.model, topo, topo_ini, 1, input.scaling, pool );
                }
                // Count
                if ( input.model.reseed_mode == 0 ) CountPartCell_OLD( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );
                if ( input.model.reseed_mode == 1 ) CountPartCell( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );
                if ( input.model.reseed_mode == 2 ) CountPartCell_v2( &particles, &mesh, input.model, topo, topo_ini, 0, input.scaling, pool );

                LOG_INFO(GREEN "After re-seeding :" RESET);
                LOG_INFO(GREEN "Initial number of particles = %d --- max allowed: %d" RESET, particles.Nb_part_ini, particles.Nb_part_max);
                LOG_INFO(GREEN "Old number of particles     = %d" RESET, NumPartOld           );
                LOG_INFO(GREEN "New number of particles     = %d" RESET, particles.Nb_part    );

                LOG_TIME("CountPartCell: %lf sec", (omp_get_wtime() - t_omp) );
                dt_reseeding += omp_get_wtime() - t_omp;

                // Remove particles that would be above the surface
                if (input.model.free_surface == 1 ) {
                    CleanUpSurfaceParticles( &particles, &mesh, topo, input.scaling );
                    CellFlagging( &mesh, input.model, topo, input.scaling );
                }
            }
            input.model.dt = dt_solve;
        }

        // Free solution arrays
        SFree( &Stokes );
        if ( NeedJacobian ) SFree( &Jacob );
        SFree( &StokesA );
        SFree( &StokesB );
        SFree( &StokesC );
        SFree( &StokesD );
        if ( NeedJacobian ) {
            SFree( &JacobA );
            SFree( &JacobB );
            SFree( &JacobC );
            SFree( &JacobD );
        }
        DoodzFree( Stokes.eqn_u );
        DoodzFree( Stokes.eqn_v );
        DoodzFree( Stokes.eqn_p );
        if ( NeedJacobian ) {
            DoodzFree( Jacob.eqn_u );
            DoodzFree( Jacob.eqn_v );
            DoodzFree( Jacob.eqn_p );
        }

        dt_post_solve = (omp_get_wtime() - t_post_solve0) - dt_thermal - dt_advection - dt_free_surface - dt_reseeding - dt_melting - dt_gse - dt_anisotropy;
        LOG_TIME("Post-solve updates: %.3f sec", dt_post_solve);

        //------------------------------------------------------------------------------------------------------------------------------//

        // Write output data
        if ( input.model.writer == 1 && input.model.step % input.model.writer_step == 0 ) {

            LOG_INFO("*************************************");
            LOG_INFO("********* Write output files ********");
            LOG_INFO("*************************************");

            double t_out0 = omp_get_wtime();

            // Breakpoint file
            t_omp = (double)omp_get_wtime();
            if (input.model.delete_breakpoints == 1 ) DeletePreviousBreakpoint(input.model.step, input.model.writer_step  );
            MakeBreakpointParticles( &particles, &mesh, &topo_chain, &topo_chain_ini, input.model, &topo, &topo_ini, input.scaling );
            // UpdateInputFile( inputFileName, input.model.step);
            LOG_TIME("Breakpoint file write: %lf sec", (omp_get_wtime() - t_omp));

            // Visualisation file
#ifndef _VG_
            t_omp = (double)omp_get_wtime();
            WriteOutputHDF5( &mesh, &particles, &topo, &topo_chain, input.model, Nmodel, BaseOutputFileName, input.materials, input.scaling );
            if (input.model.writer_markers == 1 ) WriteOutputHDF5Particles( &mesh, &particles, &topo, &topo_chain, &topo_ini, &topo_chain_ini, input.model, BaseParticleFileName, input.materials, input.scaling );
            LOG_TIME("Output file write: %lf sec", (omp_get_wtime() - t_omp));
#endif
            dt_output += omp_get_wtime() - t_out0;
        }

        LOG_TIME("Total timestep calculation time = %lf sec", (double)((double)omp_get_wtime() - t_omp_step) );
        {
            double time_ma_log = input.model.time * input.scaling.t / (1e6 * 365.25 * 24 * 3600);
            LOG_TIME("  Model time: %.6f Ma | wall=%.3f sec", time_ma_log, (double)(omp_get_wtime() - t_omp_step));
        }
        if (input.model.mechanical == 1) {
            double wall_total = (double)(omp_get_wtime() - t_omp_step);
            double tracked = dt_interp + dt_stokes_setup + dt_rheology_total + dt_assembly_total + dt_solve_total + dt_nl_overhead + dt_thermal + dt_advection + dt_free_surface + dt_reseeding + dt_melting + dt_anisotropy + dt_gse + dt_post_solve + dt_output;
            double coverage = (wall_total > 0) ? 100.0 * tracked / wall_total : 0.0;
            LOG_TIME("  Breakdown: interp=%.3f stokes_setup=%.3f rheology=%.3f assembly=%.3f solve=%.3f nl_overhead=%.3f post_solve=%.3f sec (%d iterations, %.1f%% coverage)", dt_interp, dt_stokes_setup, dt_rheology_total, dt_assembly_total, dt_solve_total, dt_nl_overhead, dt_post_solve, Nmodel.nit, coverage);
        }
        {
            struct rusage ru;
            double peak_mb = 0, user_s = 0, sys_s = 0;
            if (getrusage(RUSAGE_SELF, &ru) == 0) {
#ifdef __APPLE__
                peak_mb = (double)ru.ru_maxrss / (1024.0 * 1024.0);  // macOS: bytes
#else
                peak_mb = (double)ru.ru_maxrss / 1024.0;             // Linux: KB
#endif
                user_s  = (double)ru.ru_utime.tv_sec + (double)ru.ru_utime.tv_usec / 1e6;
                sys_s   = (double)ru.ru_stime.tv_sec + (double)ru.ru_stime.tv_usec / 1e6;
                LOG_DBG("Memory: peak RSS = %.1f MB, user CPU = %.1f s, sys CPU = %.1f s", peak_mb, user_s, sys_s);
            }
            if (perf_csv) {
                double wall_s = (double)(omp_get_wtime() - t_omp_step);
                double time_ma = input.model.time * input.scaling.t / (1e6 * 365.25 * 24 * 3600);
                fprintf(perf_csv, "%d,%.4f,%.6e,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%d,%.1f,%.1f,%.1f\n",
                        input.model.step, wall_s, time_ma,
                        dt_rheology_total, dt_assembly_total, dt_solve_total,
                        dt_thermal, dt_advection, dt_free_surface, dt_reseeding,
                        dt_melting, dt_anisotropy, dt_gse, dt_output,
                        dt_interp, dt_stokes_setup, dt_nl_overhead, dt_post_solve,
                        Nmodel.nit, particles.Nb_part,
                        Stokes.neq_mom, Stokes.neq_cont,
                        peak_mb, user_s, sys_s);
                fflush(perf_csv);
            }
        }
        {
            double model_time_s  = input.model.time * input.scaling.t;
            double model_time_ma = model_time_s / (1e6 * 365.25 * 24 * 3600);
            double dt_s          = input.model.dt  * input.scaling.t;
            double dt0_s         = input.model.dt0 * input.scaling.t;
            LOG_INFO("Model time = %2.2e sec (%.6f Ma)", model_time_s, model_time_ma);
            LOG_INFO("Current dt = %2.2e sec, Old dt = %2.2e sec", dt_s, dt0_s);
        }

        mdoodz_log_flush();

        if (error==1) exit(1);
    
    }

    //------------------------------------------------------------------------------------------------------------------------------//
    //------------------------------------------------------------------------------------------------------------------------------//
    //                                           END TIME LOOP : c'est fini les Doud'series...
    //------------------------------------------------------------------------------------------------------------------------------//
    //------------------------------------------------------------------------------------------------------------------------------//

    if (input.model.gnuplot_log_res == 1) pclose(GNUplotPipe);

    // Free thermal solver
    if ( ThermalSolver.Lfact != NULL ) cholmod_free_factor( &ThermalSolver.Lfact, &ThermalSolver.c );
    cholmod_finish( &ThermalSolver.c );

    //    // Free markers chains
    if (input.model.free_surface == 1 ) FreeMarkerChain( &topo,     &topo_chain     );
    if (input.model.free_surface == 1 ) FreeMarkerChain( &topo_ini, &topo_chain_ini );

    // Free Phase diagrams if activated
    if (input.model.isPD == 1 ) FreePhaseDiagrams( &input.model );
    //
    // Free particle arrays
    PartFree( &particles, &input.model );

    // Free arrays
    // Free interpolation buffer pool
    InterpBufPoolFree(pool);

    GridFree( &mesh, &input.model );

    if (input.flux) {
      free(input.flux);
    }

    if (input.crazyConductivity) {
        free(input.crazyConductivity->phases);
        free(input.crazyConductivity);
    }
    // Free char*'s
    free(BaseOutputFileName);
    free(BaseParticleFileName);
    free(input.model.import_file);
    free(input.model.import_files_dir);
    free(input.model.writer_subfolder);
    free(input.model.initial_markers_file);
    // free(input.model.description);

    NmodelFree(Nmodel);

    // just for the quartz-coesite case
    for ( int k=0; k< input.model.Nb_phases; k++) {

        if (input.materials.density_model[k] == 4 ) {
            LOG_INFO("Unloading 1D diagram for coesite quartz only baby...");
            DoodzFree(input.model.PD1Drho[k]);
        }
    }
    DoodzFree(input.model.PD1DnP);
    DoodzFree(input.model.PD1Drho);
    DoodzFree(input.model.PD1Dmin);
    DoodzFree(input.model.PD1Dmax);
    if (input.model.kinetics==1 ) DoodzFree(input.model.kin_dG);

    LOG_INFO("********************************************************");
    LOG_INFO("************* Ending MDOODZ 7.0 simulation *************");
    LOG_INFO("********************************************************");

    if (perf_csv) fclose(perf_csv);
    mdoodz_log_shutdown();
}
