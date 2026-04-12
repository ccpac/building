#include "myheader.h"

int main(){
    // Global Controls
    int run_synthetic = 1;

    // Reading Data Files and Assessing Number of Days
    int Ndays;
    double *data = NULL;
    if(read_data(&data, &Ndays) != 0){
        return EXIT_FAILURE;
    }

    // Setting parameters struct
    params_ip params;
    params.Ndays = Ndays;
    params.Ndat = Ndays;
    parameters(0, &params);

    // Reestructuring data
    double *vy_full = calloc(3 * Ndays, sizeof(double));
    double *vye_full = calloc(3 * Ndays, sizeof(double));
    for(int i = 0; i < Ndays; i++){
        params.vt[i] = data[i];
        vy_full[3 * i] = data[Ndays + i];
        vy_full[3 * i + 1] = data[2 * Ndays + i];
        vy_full[3 * i + 2] = data[3 * Ndays + i];
        vye_full[3 * i] = vy_full[3 * i];
        vye_full[3 * i + 1] = vy_full[3 * i + 1];
        vye_full[3 * i + 2] = vy_full[3 * i + 2];
        params.vT0[i] = data[4 * Ndays + i];
    }

    // Simulate synthetic measurements 
    if(!run_synthetic){
        printf("Using real measurements...\n");
    }else
    {
        char filename[] = "synthetic_data.txt";
        FILE *fp = fopen(filename, "r");
        int rebuild_synthetic = (fp == NULL);
        if(fp != NULL){
            fseek(fp, 0, SEEK_END);
            rebuild_synthetic = (ftell(fp) == 0);
            fclose(fp);
        }

        if(rebuild_synthetic){
            printf("Synthetic data not found. Running a new simulation...\n");
            fp = fopen(filename, "w");
            if(fp == NULL){
                perror("Error creating synthetic data file");
                free(data);
                free(vy_full);
                parameters(1, &params);
                return EXIT_FAILURE;
            }

            const gsl_odeiv2_step_type *T = gsl_odeiv2_step_rk8pd;
            gsl_odeiv2_system sys = {func, NULL, params.Nx, &params};
            gsl_odeiv2_driver *driver = gsl_odeiv2_driver_alloc_y_new(&sys, T, 1e-6, 1e-6, 0.0);
            double sy = 0.5; // Standard deviation of noise
            gsl_rng_env_setup();
            gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
            gsl_rng_set(rng, 12345UL);

            for(int i = 0; i < params.Nx; i++) params.vT[i] = params.vT0[0];
            double t = params.vt[0] * 3600.;
            for(int it = 0; it < Ndays; it++){
                double ti = params.vt[it] * 3600.;
                params.vT0[it] = T0(params.vt[it]);
                params.T0 = params.vT0[it];
                params.q = heat_flux(params.vt[it]);
                gsl_odeiv2_driver_apply(driver, &t, ti, params.vT);
                vye_full[3 * it] = params.vT[params.i1];
                vye_full[3 * it + 1] = params.vT[params.i2];
                vye_full[3 * it + 2] = params.vT[params.i3];
                vy_full[3 * it] = vye_full[3 * it] + gsl_ran_gaussian(rng, sy);
                vy_full[3 * it + 1] = vye_full[3 * it + 1] + gsl_ran_gaussian(rng, sy);
                vy_full[3 * it + 2] = vye_full[3 * it + 2] + gsl_ran_gaussian(rng, sy);
                fprintf(fp, "%lf %lf %lf %lf %lf %lf %lf %lf %lf\n", 
                    params.vt[it], 
                    vye_full[3 * it], 
                    vye_full[3 * it + 1], 
                    vye_full[3 * it + 2], 
                    vy_full[3 * it],
                    vy_full[3 * it + 1],
                    vy_full[3 * it + 2],
                    params.vT0[it], 
                    params.q
                );
                printf("Time step %d/%d completed.\n", it + 1, Ndays);
            }
            gsl_rng_free(rng);
            gsl_odeiv2_driver_free(driver);
            fclose(fp);
        }else{
            fp = fopen(filename, "r");
            if(fp == NULL){
                perror("Error opening synthetic data file");
                free(data);
                free(vy_full);
                parameters(1, &params);
                return EXIT_FAILURE;
            }
            printf("Synthetic data found. Reading...\n");
            for(int it = 0; it < Ndays; it++){
                double dum;
                if(fscanf(fp, "%lf %lf %lf %lf %lf %lf %lf %lf %lf", 
                    &params.vt[it],
                    &vye_full[3 * it],
                    &vye_full[3 * it + 1],
                    &vye_full[3 * it + 2], 
                    &vy_full[3 * it], 
                    &vy_full[3 * it + 1], 
                    &vy_full[3 * it + 2], 
                    &params.vT0[it], 
                    &dum) != 9){
                    fprintf(stderr, "Malformed synthetic data at row %d\n", it);
                    fclose(fp);
                    free(data);
                    free(vy_full);
                    free(vye_full);
                    parameters(1, &params);
                    return EXIT_FAILURE;
                }
            }
            fclose(fp);
        }
    }
    // Allocating vectors and matrices for the inverse problem
    params.vy = gsl_vector_calloc(3 * params.Nfts);

    gsl_multifit_nlinear_fdf fdf;
    fdf.f = residuals;
    fdf.df = NULL; // Still letting GSL approximate the Jacobian
    fdf.fvv = NULL;
    fdf.n = 3 * params.Nfts;
    fdf.p = 1;
    fdf.params = &params;

    gsl_multifit_nlinear_parameters fdf_params = gsl_multifit_nlinear_default_parameters();
    gsl_multifit_nlinear_workspace *w = gsl_multifit_nlinear_alloc(
        gsl_multifit_nlinear_trust, &fdf_params, fdf.n, fdf.p);
    gsl_vector *x = gsl_vector_calloc(fdf.p);

    // Sequential Function Specification Method
    FILE *fp = fopen("estimates.txt", "w");
    for(int i = 0; i < params.Nx; i++) params.vT[i] = params.vT0[0];
    params.T0 = params.vT0[0];
    gsl_vector_set(x, 0, 250.);  // Starting guess
    for(int it = 0; it < Ndays - params.Nfts; it++){
        // Set the current time step
        params.it = it;
        
        // Assembling the vector of measurements
        for(int j = 0; j < params.Nfts; j++){
            gsl_vector_set(params.vy, 3 * j + 0, vy_full[3 * (it + j + 1) + 0]);
            gsl_vector_set(params.vy, 3 * j + 1, vy_full[3 * (it + j + 1) + 1]);
            gsl_vector_set(params.vy, 3 * j + 2, vy_full[3 * (it + j + 1) + 2]);
        }

        // Initialize the solver with initial guess
        gsl_multifit_nlinear_init(x, &fdf, w);

        int status, info;
        int c = 0;
        do {
            c++;
            //printf("%d\n", c);
            status = gsl_multifit_nlinear_iterate(w);
            //printf("d = %d, dp = %e\n", c, gsl_vector_get(w->x, 0));
        
            if (status) break;
            status = gsl_multifit_nlinear_test(1e-15, 0., 0.0, &info, w);
        } while (status == GSL_CONTINUE);

        // Store the result
        {
            const gsl_vector *xsol = gsl_multifit_nlinear_position(w);
            gsl_vector_memcpy(x, xsol);
            params.q = gsl_vector_get(xsol, 0);
        }
        forward_problem(it, NULL, &params);
        
        // Output Panel
        gsl_vector *vdum = gsl_multifit_nlinear_residual(w);
        double T1, T2, T3, ye1, ye2, ye3, y1, y2, y3, phi;
        gsl_blas_ddot(vdum, vdum, &phi);
        T1 = params.vT[params.i1];
        T2 = params.vT[params.i2];
        T3 = params.vT[params.i3];
        ye1 = vye_full[3 * (it + 1) + 0];
        ye2 = vye_full[3 * (it + 1) + 1];
        ye3 = vye_full[3 * (it + 1) + 2];
        y1 = gsl_vector_get(params.vy, 0);
        y2 = gsl_vector_get(params.vy, 1);
        y3 = gsl_vector_get(params.vy, 2);
        printf("---------------- IT %d ----------------\n", it);
        printf("t [h] = %e, q [W/m2] = %e, phi = %e\n", params.vt[it], gsl_vector_get(x, 0), phi);
        printf("T1 [ºC] = %e | %e | %e \nT2 [ºC] = %e | %e | %e\nT3 [ºC] = %e | %e | %e\n", 
            y1, T1, fabs(y1 - T1)/y1 * 100.,
            y2, T2, fabs(y2 - T2)/y2 * 100.,
            y3, T3, fabs(y3 - T3)/y3 * 100.);
        fprintf(fp, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf\n",
            params.vt[it], params.vt[it + 1], ye1, y1, T1, ye2, y2, T2, ye3, y3, T3, gsl_vector_get(x, 0));
        fflush(fp);
    }

    // Freeing allocated memory
    fclose(fp);
    free(data);
    free(vy_full);
    free(vye_full);
    parameters(1, &params);
    gsl_multifit_nlinear_free(w);
    gsl_vector_free(x);
    return 0;
}
