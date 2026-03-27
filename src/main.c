#include "myheader.h"

int main(){
    // Setting parameters
    params_ip params;
    params.Nx = 100;
    params.L = 0.50;
    params.L1 = 0.02;
    params.L2 = 0.30;
    params.x1 = 0.08;
    params.x2 = 0.27;
    params.x3 = 0.45;
    params.dx = params.L/(double)params.Nx;
    x2i(&params);
    params.rhoc1 = 2.2e6;
    params.rhoc2 = 2.8e6;
    params.rhoc3 = 1.6e6;
    params.k1 = 0.8;
    params.k2 = 2.3;
    params.k3 = 1.75;
    params.T0 = 15.0;
    params.q = 100.;
    params.Nfts = 5;
    // Reading data and assembling measurement and T @ x = 0 vectors
    /* vy rationale 
        vy_full = [T1_0, T2_0, T3_0, T1_1, T2_1, T3_1, ..., T1_Ndays-1, T2_Ndays-1, T3_Ndays-1]
        vy = [T1_0, T2_0, T3_0, T1_1, T2_1, T3_1, ..., T1_Nfts-1, T2_Nfts-1, T3_Nfts-1]
    */
    int Ndays;
    double *data = NULL;
    read_data(&data, &Ndays);

    double *vy_full = calloc(3 * Ndays, sizeof(double));
    double *vT0 = calloc(Ndays, sizeof(double));
    double *vt = calloc(Ndays, sizeof(double));
    for(int i = 0; i < Ndays; i++){
        vt[i] = data[i];
        vy_full[3 * i] = data[Ndays + i];
        vy_full[3 * i + 1] = data[2 * Ndays + i];
        vy_full[3 * i + 2] = data[3 * Ndays + i];
        vT0[i] = data[4 * Ndays + i];
    }
    // Allocating vectors and matrices for the inverse problem
    
    double dp = 0.;
    double p = 100.;
    double h = 1.e-5;
    double tol = 1.e-3;
    int count, max_iter = 100;
    params.vy = gsl_vector_calloc(3 * params.Nfts);
    gsl_vector *vf = gsl_vector_calloc(3 * params.Nfts);
    gsl_vector *vfp = gsl_vector_calloc(3 * params.Nfts);
    gsl_vector *mJ = gsl_vector_calloc(3 * params.Nfts);
    gsl_vector *vr = gsl_vector_calloc(3* params.Nfts);
    double mJ2;

    params.vT = calloc(params.Nx, sizeof(double));
    double *vTd = calloc(params.Nx, sizeof(double));

    params.vt = calloc(params.Nfts, sizeof(double));
    params.vT0 = calloc(params.Nfts, sizeof(double));

    // Create synthetic data
    char synthetic_data[] = "synthetic_data.txt";
    if(1){
        FILE *fp0 = fopen(synthetic_data, "r");
        if(fp0 != NULL){
            printf("Synthetic data file already exists. Skipping creation.\n");
            double dum1, dum2;
            for(int it = 0; it < Ndays - 1; it++){
                fscanf(fp0, "%lf %lf %lf %lf %lf %lf", &dum1, &dum2, &vy_full[3 * it], &vy_full[3 * it + 1], &vy_full[3 * it + 2], &vT0[it]);
            }
            fclose(fp0);
        } else {
            printf("Synthetic data file not found. Generating...\n");
            fflush(stdout);
            double sigma = 0.5;
            gsl_rng_env_setup();
            const gsl_rng_type *T = gsl_rng_default;
            gsl_rng *r = gsl_rng_alloc(T);
            gsl_rng_set(r, 12345);
            for(int i = 0; i < params.Nx; i++) params.vT[i] = params.T0;
            FILE *fp1 = fopen(synthetic_data, "w");
            for(int it = 0; it < Ndays - 1; it++){
                params.q = heat_flux(vt[it]);
                vT0[it] = T0(vt[it]);
                forward_problem(it, 1, vt, params.vy, params.vT, vT0, &params);
                fprintf(fp1, "%e %e %e %e %e %e\n", vt[it], params.q, params.vT[params.i1], params.vT[params.i2], params.vT[params.i3], vT0[it]);
                vy_full[3 * it] = params.vT[params.i1] + sigma * gsl_ran_gaussian(r, 1.0);
                vy_full[3 * it + 1] = params.vT[params.i2] + sigma * gsl_ran_gaussian(r, 1.0);
                vy_full[3 * it + 2] = params.vT[params.i3] + sigma * gsl_ran_gaussian(r, 1.0);
                printf("-------------------SYNTHETIC DATA-------------------\n");
                printf("Time: %f, Estimated q: %e\n", vt[it], params.q);
                printf("Temperatures - Exact / Experimental\n");
                printf("T1: %e / %e\n", vy_full[3 * it], params.vT[params.i1]);
                printf("T2: %e / %e\n", vy_full[3 * it + 1], params.vT[params.i2]);
                printf("T3: %e / %e\n", vy_full[3 * it + 2], params.vT[params.i3]);
                printf("Tx0: %e\n", vT0[it]);
            }
            fclose(fp1);
            gsl_rng_free(r);
            printf("Done.\n");
        }
    }
    // Preparing Nonlinear Least Squares Solver
    gsl_multifit_nlinear_fdf fdf;
    fdf.f = residuals;
    fdf.df = NULL;
    fdf.fvv = NULL;
    fdf.n = 3 * params.Nfts;
    fdf.p = 1;
    fdf.params = &params;

    gsl_multifit_nlinear_parameters fdf_params = gsl_multifit_nlinear_default_parameters();

    gsl_multifit_nlinear_workspace *work = gsl_multifit_nlinear_alloc(gsl_multifit_nlinear_trust, &fdf_params, fdf.n, fdf.p);

    gsl_vector *vp = gsl_vector_calloc(1);
    gsl_vector_set(vp, 0, 0.0);

    gsl_multifit_nlinear_init(vp, &fdf, work);

    // Solving The Inverse Problem
    printf("Solving the inverse problem.\n");
    FILE *fp2 = fopen("estimates.txt", "w");
    for(int i = 0; i < params.Nx; i++) params.vT[i] = params.T0;
    for(int it = 0; it < Ndays - 1 - params.Nfts; it++){
        // Assembly vy from vy_full
        for(int i = 0; i < params.Nfts; i++){
            gsl_vector_set(params.vy, 3 * i, vy_full[3 * (it + i)]);
            gsl_vector_set(params.vy, 3 * i + 1, vy_full[3 * (it + i + 1)]);
            gsl_vector_set(params.vy, 3 * i + 2, vy_full[3 * (it + i + 2)]);
            params.vt[i] = vt[it + i];
            params.vT0[i] = vT0[it + i];
        }

        int status, info;
        do{
            status = gsl_multifit_nlinear_iterate(work);
            printf("%e\n",gsl_vector_get(work->x,0));
        }while(status == GSL_CONTINUE);
        return 0;


        /**********************
        count = 0;
        do{
            count++;
        // Calculate sensitivity matrix
            params.q = p;
            for(int i = 0; i < params.Nx; i++) params.vT[i] = params.vT[i];
            forward_problem(it, params.Nfts, vt, vf, params.vT, params.vT0, &params);
            params.q = p * (1.0 + h);
            for(int i = 0; i < params.Nx; i++) params.vT[i] = params.vT[i];
            forward_problem(it, params.Nfts, vt, vfp, params.vT, params.vT0, &params);
            for(int i = 0; i < 3* params.Nfts; i++) gsl_vector_set(mJ, i, (gsl_vector_get(vfp, i) - gsl_vector_get(vf, i))/(h * p));
        // Assembly Fisher Information Matrix and solve LS problem
            for(int i = 0; i < 3 * params.Nfts; i++)gsl_vector_set(vr, i, gsl_vector_get(vy, i) - gsl_vector_get(vf, i));
            gsl_blas_ddot(mJ, mJ, &mJ2);
            gsl_blas_ddot(mJ, vr, &dp);
        // Update parameter and test convergence
            dp /= mJ2;
            p += dp;
            //printf("Time: %f, Iter: %d, Estimate/Delta: %e %e, Tx0 = %e\n", vt[it], count, p, dp, vT0[it]);
        } while(fabs(dp/p) > tol && count < max_iter);
        **********************/

        forward_problem(it, params.Nfts, vt, vf, params.vT, params.vT0, &params);
        printf("-------------------ESTIMATES-------------------\n");
        printf("Time: %f, Estimated q: %e\n", vt[it], p);
        printf("Temperatures - Measured / Estimated / Rel. Dif.:\n");
        printf("T1: %e / %e / %.2f %%\n", vy_full[3 * it], params.vT[params.i1], 100. * (vy_full[3 * it] - params.vT[params.i1])/vy_full[3 * it]);
        printf("T2: %e / %e / %.2f %%\n", vy_full[3 * it + 1], params.vT[params.i2], 100. * (vy_full[3 * it + 1] - params.vT[params.i2])/vy_full[3 * it + 1]);
        printf("T3: %e / %e / %.2f %%\n", vy_full[3 * it + 2], params.vT[params.i3], 100. * (vy_full[3 * it + 2] - params.vT[params.i3])/vy_full[3 * it + 2]);
        printf("Tx0: %e\n", params.vT0[it]);
        printf("Iterations: %d, mJ2: %e, eps: %e\n", count, mJ2, fabs(dp/p));
        fprintf(fp2, "%e %e %e %e %e %e %e %e\n", vt[it], p, vy_full[3 * it], params.vT[params.i1], vy_full[3 * it + 1], params.vT[params.i2], vy_full[3 * it + 2], params.vT[params.i3]);
        fflush(fp2);
    }

    // Releasing pointers
    fclose(fp2);
    free(data);
    free(vy_full);
    free(params.vt);
    free(params.vT0);
    gsl_vector_free(params.vy);
    gsl_vector_free(vf);
    gsl_vector_free(mJ);
    gsl_vector_free(vr);
    return 0;
}