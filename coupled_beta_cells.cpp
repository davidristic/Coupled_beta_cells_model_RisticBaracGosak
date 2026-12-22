#include<iostream>
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<random>
#include<vector>
#include<algorithm>
#include<iomanip>
#include <chrono>
#pragma warning(disable:4996)
#include <filesystem>

const char* OUTPUT_DIR =
"output";

FILE* out, * out1, * out2, * out3, *out4, *out5, *out6, *out7, *out8, *out9, *out10;
FILE* out_hetero, * out_hetero2;
const int maxSIZE = 201;
void seed(long seed);
long randl(long num);
double randd(void);
double gasdev(void);
long ksz_num[256];
int ksz_i;
long seme, idum;
double fac, rsq, v1, v2;
#define RANKSZ_MAX 2147483648.0
#define PI acos(-1)

double xk[maxSIZE], yk[maxSIZE], c_w0[maxSIZE][maxSIZE];
double cpl[maxSIZE], cpl_F6P[maxSIZE], cpl_FBP[maxSIZE];  // Electrical and metabolic coupling terms
int e[maxSIZE][maxSIZE], fp[maxSIZE][maxSIZE], fr[maxSIZE][maxSIZE], fs[maxSIZE][maxSIZE], degree[maxSIZE], max_degree, min_degree, vozli_po_degree[maxSIZE], vozli_po_connectivity[maxSIZE];
double Rpov1;

double K1[maxSIZE][11], K2[maxSIZE][11], temp_val[maxSIZE][11];

double n[maxSIZE];
double V[maxSIZE];
double c[maxSIZE];
double cer[maxSIZE];
double cam[maxSIZE];
double ADP[maxSIZE];
double F6P[maxSIZE];
double FBP[maxSIZE];
double ADPm[maxSIZE];
double NADHm[maxSIZE];
double PSIm[maxSIZE];

double m_inf[maxSIZE];
double Ica[maxSIZE];
double n_inf[maxSIZE];
double Ik[maxSIZE];
double g_inf[maxSIZE];
double Ikca[maxSIZE];
double ATP[maxSIZE];
double mgADP[maxSIZE];
double ADP3m[maxSIZE];
double ATP4m[maxSIZE];
double katpo[maxSIZE];
double Ikatp[maxSIZE];
double Jmem[maxSIZE];
double Jer[maxSIZE];
double Juni[maxSIZE];
double JNaCa[maxSIZE];
double Jm[maxSIZE];
double AMP[maxSIZE];
double Jpfk[maxSIZE];
double s_inf[maxSIZE];
double Jgpdh[maxSIZE];
double ATPm[maxSIZE];
double Jant[maxSIZE];
double Jhyd[maxSIZE];
double b2[maxSIZE];
double JF1F0[maxSIZE];
double J0[maxSIZE];
double NADm[maxSIZE];
double Jpdh[maxSIZE];
double Jdh[maxSIZE];
double JHleak[maxSIZE];
double JHres[maxSIZE];
double JHatp[maxSIZE];

double nim[maxSIZE];
double sm[maxSIZE];
double gca[maxSIZE];
double Vca[maxSIZE];
double nin[maxSIZE];
double sn[maxSIZE];
double gk[maxSIZE];
double Vk[maxSIZE];
double kd[maxSIZE];
double gkca[maxSIZE];
double atot[maxSIZE];
double kdd[maxSIZE];
double ktd[maxSIZE];
double ktt[maxSIZE];
double gkatpbar[maxSIZE];
double alpha[maxSIZE];
double Vcyt[maxSIZE];
double kpmca[maxSIZE];
double kserca[maxSIZE];
double pleak[maxSIZE];
double p21[maxSIZE];
double p22[maxSIZE];
double p23[maxSIZE];
double p24[maxSIZE];
double k1, k2, k3, k4, f13, f23, f41, f42, f43;
double vpfk[maxSIZE];
double kpfk[maxSIZE];
double kCaPDH[maxSIZE];
double amtot[maxSIZE];
double p19[maxSIZE];
double FRT[maxSIZE];
double p20[maxSIZE];
double khyd[maxSIZE];
double khydbas[maxSIZE];
double p13[maxSIZE];
double p16[maxSIZE];
double p14[maxSIZE];
double p15[maxSIZE];
double p4[maxSIZE];
double p5[maxSIZE];
double p6[maxSIZE];
double p7[maxSIZE];
double nadmtot[maxSIZE];
double vpdh[maxSIZE];
double KNADHmPDH[maxSIZE];
double vdh[maxSIZE];
double kCaDH[maxSIZE];
double KNADHmDH[maxSIZE];
double p17[maxSIZE];
double p18[maxSIZE];
double p8[maxSIZE];
double p9[maxSIZE];
double p10[maxSIZE];
double p11[maxSIZE];
double cm[maxSIZE];
double taun[maxSIZE];
double fca[maxSIZE];
double Jgk[maxSIZE];
double sigmaer[maxSIZE];
double sigmam[maxSIZE];
double Cmito[maxSIZE];
double vgk = 0.0037;
double kgk = 19000.0;
double G;

// Cell-to-cell heterogeneity parameters
double gkatpbar_hetero;
double vpdh_hetero;

// false = original random assignment
// true  = spatially correlated gKATP assignment
const bool USE_SPATIALLY_CORRELATED_GKATP = false;

// ell = this factor * Rpov1
const double SPATIAL_CORRELATION_LENGTH_FACTOR = 1.2;

// Controls the particular spatial pattern
const unsigned int SPATIAL_FIELD_SEED = 24681357u;

double t, dt, T;
int SIZE;
double K;  // Electrical coupling coefficient
double Km_F6P;  // Metabolic coupling coefficient for F6P
double Km_FBP;  // Metabolic coupling coefficient for FBP

int ii, jj, kk, ll, count, counter;

char name[1000];

void random_geo_network(void);
void degree_count(void);
void spatially_reorder_gkatp(void);
void model(void);
void equations(void);
void RK2(void);

std::vector<std::vector<int>> neighbours;

int main() {

    std::error_code ec;
    std::filesystem::create_directories(OUTPUT_DIR, ec);
    if (!ec) {
        std::filesystem::current_path(OUTPUT_DIR, ec);
    }
    if (ec) {
        std::cerr << "Cannot use output directory " << OUTPUT_DIR << ": " << ec.message() << '\n';
        return EXIT_FAILURE;
    }

    // Random seed for the main network in the manuscript
    seed(1234);

    SIZE = 150;  // Number of beta cells
    Rpov1 = sqrt((6.0) / (PI * SIZE));
    t = 0.0;
    dt = 1.0;
    T = 30000000.0;
    K = 1.0;
    Km_F6P = 0.00000004;  // Metabolic coupling coefficient
    Km_FBP = 0.0000004;
    counter = 10;

    // Start measuring time
    auto start_time = std::chrono::high_resolution_clock::now();
    model();
    // Stop measuring time
    auto end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end_time - start_time;
    std::cerr << "T = " << elapsed.count() << std::endl;

    return 0;
}

void model(void) {

    random_geo_network();
    degree_count();

    out = fopen("data_mean.dat", "w");

    out1 = fopen("data_cells_Ca.dat", "w");

    out2 = fopen("data_cells_V.dat", "w");

    out3 = fopen("data_cells_FBP.dat", "w");

    out4 = fopen("data_cells_F6P.dat", "w");
    out5 = fopen("data_cells_CaER.dat", "w");
    out6 = fopen("data_cells_CaMito.dat", "w");
    out7 = fopen("data_cells_ADP.dat", "w");
    out8 = fopen("data_cells_ADPMito.dat", "w");
    out9 = fopen("data_cells_NADHMito.dat", "w");
    out10 = fopen("data_cells_PSIMito.dat", "w");

    out_hetero = fopen("cell_heterogeneity.dat", "w");
    out_hetero2 = fopen("heterogeneity_parameters.dat", "w");

    t = 0.0;
    count = 0;

    vpdh_hetero = 0.067;
    gkatpbar_hetero = 0.05;

    fprintf(out_hetero2, "%.4lf %.4lf\n", gkatpbar_hetero, vpdh_hetero);
    fclose(out_hetero2);

    for (int cell = 0; cell < SIZE; cell++) {
        nim[cell] = -20.0;
        sm[cell] = 12.0;
        gca[cell] = 1000.0;
        Vca[cell] = 25.0;
        nin[cell] = -16.0;
        sn[cell] = 5.0;
        gk[cell] = 2700.0;
        Vk[cell] = -75.0;
        kd[cell] = 0.5;
        gkca[cell] = 750.0;
        atot[cell] = 3000.0;
        kdd[cell] = 17.0;
        ktd[cell] = 26.0;
        ktt[cell] = 1.0;
        gkatpbar[cell] = 1.0 * 19200.0 * (1.0 + gkatpbar_hetero * 2.0 * (randd() - 0.5));
        alpha[cell] = 5.18E-18;
        Vcyt[cell] = 1.15E-12;
        kpmca[cell] = 0.2;
        kserca[cell] = 0.4;
        pleak[cell] = 2.0E-4;
        p21[cell] = 0.013;
        p22[cell] = 1.6;
        p23[cell] = 0.0015;
        p24[cell] = 0.016;
        k1 = 30.0;
        k2 = 1.0;
        k3 = 50000.0;
        k4 = 1000.0;
        f13 = 0.02;
        f23 = 0.2;
        f41 = 20.0;
        f42 = 20.0;
        f43 = 20.0;
        vpfk[cell] = 0.01;
        kpfk[cell] = 0.06;
        kCaPDH[cell] = 1.5;
        amtot[cell] = 15000.0;
        p19[cell] = 0.6;
        FRT[cell] = 0.037;
        p20[cell] = 2.0;
        khyd[cell] = 1.864E-6;
        khydbas[cell] = 6.48E-7;
        p13[cell] = 10000.0;
        p16[cell] = 4.0;
        p14[cell] = 190.0;
        p15[cell] = 8.5;
        p4[cell] = 5.28;
        p5[cell] = 250.0;
        p6[cell] = 165.0;
        p7[cell] = 5.0;
        nadmtot[cell] = 10000.0;
        vpdh[cell] = 1.0 * 3.0 * (1.0 + vpdh_hetero * 2.0 * (randd() - 0.5));
        KNADHmPDH[cell] = 0.7;
        vdh[cell] = 1.1;
        kCaDH[cell] = 0.08;
        KNADHmDH[cell] = 1.3;
        p17[cell] = 0.0014;
        p18[cell] = 0.02;
        p8[cell] = 7.4;
        p9[cell] = 100.0;
        p10[cell] = 165.0;
        p11[cell] = 5.0;
        cm[cell] = 5300.0;
        taun[cell] = 20.0;
        fca[cell] = 0.01;
        Jgk[cell] = 0.001;
        sigmaer[cell] = 31.0;
        sigmam[cell] = 290.0;
        Cmito[cell] = 180.0;

        V[cell] = -45.0 + 10 * 2.0 * (randd() - 0.5);
        n[cell] = 0.0 + 0.02 * randd();
        c[cell] = 0.1 + 0.01 * 2.0 * (randd() - 0.5);
        cer[cell] = 150.0 + 10 * 2.0 * (randd() - 0.5);
        cam[cell] = 0.3 + 0.05 * 2.0 * (randd() - 0.5);

        ADP[cell] = 930.0 + 5.0 * 2.0 * (randd() - 0.5);
        F6P[cell] = 20.0 + 4.0 * 2.0 * (randd() - 0.5);
        FBP[cell] = 40.0 + 10 * 2.0 * (randd() - 0.5);
        ADPm[cell] = 14280.0 + 30.0 * 2.0 * (randd() - 0.5);
        NADHm[cell] = 4000.0 + 100 * 2.0 * (randd() - 0.5);
        PSIm[cell] = 170.0 + 0.5 * 2.0 * (randd() - 0.5);

    }
    if (USE_SPATIALLY_CORRELATED_GKATP) {
        spatially_reorder_gkatp();
    }

    for (int cell = 0; cell < SIZE; cell++) {
        fprintf(out_hetero, "%.4lf %.4lf\n",
            gkatpbar[cell], vpdh[cell]);
    }

    fclose(out_hetero);

    while (t < T) {

        double V_mean = 0.0;
        double n_mean = 0.0;
        double c_mean = 0.0;
        double cer_mean = 0.0;
        double cam_mean = 0.0;

        double ADP_mean = 0.0;
        double F6P_mean = 0.0;
        double FBP_mean = 0.0;
        double ADPm_mean = 0.0;
        double NADHm_mean = 0.0;
        double PSIm_mean = 0.0;

        if (count % counter == 0)fprintf(out1, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out2, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out3, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out4, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out5, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out6, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out7, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out8, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out9, "%lf ", t / 60000.0);
        if (count % counter == 0)fprintf(out10, "%lf ", t / 60000.0);

        G = 11000.0;
        RK2();
        for (int cell = 0; cell < SIZE; cell++) {
            V_mean += V[cell];
            n_mean += n[cell];
            c_mean += c[cell];
            cer_mean += cer[cell];
            cam_mean += cam[cell];

            ADP_mean += ADP[cell];
            F6P_mean += F6P[cell];
            FBP_mean += FBP[cell];
            ADPm_mean += ADPm[cell];
            NADHm_mean += NADHm[cell];
            PSIm_mean += PSIm[cell];

            if (count % counter == 0)fprintf(out1, "%.4f ",c[cell]);
            if (count % counter == 0)fprintf(out2, "%.4f ", V[cell]);
            if (count % counter == 0)fprintf(out3, "%.4f ", FBP[cell]);
            if (count % counter == 0)fprintf(out4, "%.4f ", F6P[cell]);
            if (count % counter == 0)fprintf(out5, "%.4f ", cer[cell]);
            if (count % counter == 0)fprintf(out6, "%.4f ", cam[cell]);
            if (count % counter == 0)fprintf(out7, "%.4f ", ADP[cell]);
            if (count % counter == 0)fprintf(out8, "%.4f ", ADPm[cell]);
            if (count % counter == 0)fprintf(out9, "%.4f ", NADHm[cell]);
            if (count % counter == 0)fprintf(out10, "%.4f ", PSIm[cell]);

        }

        V_mean /= double(SIZE);
        n_mean /= double(SIZE);
        c_mean /= double(SIZE);
        cer_mean /= double(SIZE);
        cam_mean /= double(SIZE);

        ADP_mean /= double(SIZE);
        F6P_mean /= double(SIZE);
        FBP_mean /= double(SIZE);
        ADPm_mean /= double(SIZE);
        NADHm_mean /= double(SIZE);
        PSIm_mean /= double(SIZE);

        if (count % counter == 0)fprintf(out1, "\n");
        if (count % counter == 0)fprintf(out2, "\n");
        if (count % counter == 0)fprintf(out3, "\n");
        if (count % counter == 0)fprintf(out4, "\n");
        if (count % counter == 0)fprintf(out5, "\n");
        if (count % counter == 0)fprintf(out6, "\n");
        if (count % counter == 0)fprintf(out7, "\n");
        if (count % counter == 0)fprintf(out8, "\n");
        if (count % counter == 0)fprintf(out9, "\n");
        if (count % counter == 0)fprintf(out10, "\n");
        if (count % counter == 0)fprintf(out, "%.6f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f\n", t / 60000.0, V_mean, n_mean, c_mean, cer_mean, cam_mean, ADP_mean, F6P_mean, FBP_mean, ADPm_mean, NADHm_mean, PSIm_mean);

        t = t + dt;
        count++;
    }

    fclose(out);
    fclose(out1);
    fclose(out2);
    fclose(out3);
    fclose(out4);
    fclose(out5);
    fclose(out6);
    fclose(out7);
    fclose(out8);
    fclose(out9);
    fclose(out10);

}

void equations(void) {
    for (int cell = 0; cell < SIZE; cell++) {

        Jgk[cell] = vgk * G * G / (G * G + kgk * kgk);

        m_inf[cell] = 1.0 / (1.0 + exp((nim[cell] - V[cell]) / sm[cell]));
        Ica[cell] = gca[cell] * m_inf[cell] * (V[cell] - Vca[cell]);

        n_inf[cell] = 1.0 / (1.0 + exp((nin[cell] - V[cell]) / sn[cell]));
        Ik[cell] = gk[cell] * n[cell] * (V[cell] - Vk[cell]);

        g_inf[cell] = (c[cell] * c[cell]) / (kd[cell] * kd[cell] + c[cell] * c[cell]);
        Ikca[cell] = -gkca[cell] * g_inf[cell] * (Vk[cell] - V[cell]);

        ATP[cell] = (atot[cell] + sqrt(-4.0 * ADP[cell] * ADP[cell] + (atot[cell] - ADP[cell]) * (atot[cell] - ADP[cell])) - ADP[cell]) / 2.0;
        mgADP[cell] = 0.165 * ADP[cell];
        ADP3m[cell] = 0.135 * ADP[cell];
        ATP4m[cell] = 0.05 * ATP[cell];
        katpo[cell] = (0.08 + 0.89 * (mgADP[cell] / kdd[cell]) * (mgADP[cell] / kdd[cell]) + 0.16 * (mgADP[cell] / kdd[cell])) / ((1.0 + mgADP[cell] / kdd[cell]) * (1.0 + mgADP[cell] / kdd[cell]) * (1.0 + ATP4m[cell] / ktt[cell] + ADP3m[cell] / ktd[cell]));
        Ikatp[cell] = gkatpbar[cell] * katpo[cell] * (V[cell] - Vk[cell]);

        Jmem[cell] = -(alpha[cell] * Ica[cell] / Vcyt[cell] + kpmca[cell] * c[cell]);

        Jer[cell] = kserca[cell] * c[cell] - pleak[cell] * (cer[cell] - c[cell]);

        Juni[cell] = (p21[cell] * PSIm[cell] - p22[cell]) * c[cell] * c[cell];

        JNaCa[cell] = p23[cell] * (cam[cell] - c[cell]) * exp(p24[cell] * PSIm[cell]);

        Jm[cell] = Juni[cell] - JNaCa[cell];

        AMP[cell] = ADP[cell] * ADP[cell] / ATP[cell];

        double famp = 0.02, fatp = 20.0, ffbp = 0.2, fbt = 20.0, fmt = 20.0;
        double weight1 = 1.0;
        double topa1 = 0.0;
        double bottom1 = 1.0;

        double weight2 = pow(ATP[cell], 2) / k4;
        double topa2 = topa1;
        double bottom2 = bottom1 + weight2;

        double weight3 = pow(F6P[cell], 2) / k3;
        double topa3 = topa2 + weight3;
        double bottom3 = bottom2 + weight3;

        double weight4 = pow(F6P[cell] * ATP[cell], 2) / (fatp * k3 * k4);
        double topa4 = topa3 + weight4;
        double bottom4 = bottom3 + weight4;

        double weight5 = FBP[cell] / k2;
        double topa5 = topa4;
        double bottom5 = bottom4 + weight5;

        double weight6 = (FBP[cell] * pow(ATP[cell], 2)) / (k2 * k4 * fbt);
        double topa6 = topa5;
        double bottom6 = bottom5 + weight6;

        double weight7 = (FBP[cell] * pow(F6P[cell], 2)) / (k2 * k3 * ffbp);
        double topa7 = topa6 + weight7;
        double bottom7 = bottom6 + weight7;

        double weight8 = (FBP[cell] * pow(F6P[cell] * ATP[cell], 2)) / (k2 * k3 * k4 * ffbp * fbt * fatp);
        double topa8 = topa7 + weight8;
        double bottom8 = bottom7 + weight8;

        double weight9 = AMP[cell] / k1;
        double topa9 = topa8;
        double bottom9 = bottom8 + weight9;

        double weight10 = (AMP[cell] * pow(ATP[cell], 2)) / (k1 * k4 * fmt);
        double topa10 = topa9;
        double bottom10 = bottom9 + weight10;

        double weight11 = (AMP[cell] * pow(F6P[cell], 2)) / (k1 * k3 * famp);
        double topa11 = topa10 + weight11;
        double bottom11 = bottom10 + weight11;

        double weight12 = (AMP[cell] * pow(F6P[cell] * ATP[cell], 2)) / (k1 * k3 * k4 * famp * fmt * fatp);
        double topa12 = topa11 + weight12;
        double bottom12 = bottom11 + weight12;

        double weight13 = (AMP[cell] * FBP[cell]) / (k1 * k2);
        double topa13 = topa12;
        double bottom13 = bottom12 + weight13;

        double weight14 = (AMP[cell] * FBP[cell] * pow(ATP[cell], 2)) / (k1 * k2 * k4 * fbt * fmt);
        double topa14 = topa13;
        double bottom14 = bottom13 + weight14;

        double weight15 = (AMP[cell] * FBP[cell] * pow(F6P[cell], 2)) / (k1 * k2 * k3 * ffbp * famp);
        double topa15 = topa14;
        double topb = weight15;
        double bottom15 = bottom14 + weight15;

        double weight16 = (AMP[cell] * FBP[cell] * pow(F6P[cell] * ATP[cell], 2)) / (k1 * k2 * k3 * k4 * ffbp * famp * fbt * fmt * fatp);
        double topa16 = topa15 + weight16;
        double bottom16 = bottom15 + weight16;

        Jpfk[cell] = vpfk[cell] * (topb + kpfk[cell] * topa16) / bottom16;

        s_inf[cell] = cam[cell] / (cam[cell] + kCaPDH[cell]);
        Jgpdh[cell] = s_inf[cell] * sqrt(FBP[cell]);

        ATPm[cell] = amtot[cell] - ADPm[cell];
        Jant[cell] = p19[cell] * exp(FRT[cell] * PSIm[cell] / 2.0) / (1.0 + p20[cell] * ADPm[cell] / ATPm[cell]);

        Jhyd[cell] = (khyd[cell] * c[cell] + khydbas[cell]) * ATP[cell];

        b2[cell] = p16[cell] * p13[cell] / (p13[cell] + ATPm[cell]);
        JF1F0[cell] = b2[cell] / (1.0 + exp((p14[cell] - PSIm[cell]) / p15[cell]));

        J0[cell] = p4[cell] * NADHm[cell] / ((p5[cell] + NADHm[cell]) * (1.0 + exp((PSIm[cell] - p6[cell]) / p7[cell])));

        NADm[cell] = nadmtot[cell] - NADHm[cell];
        Jpdh[cell] = vpdh[cell] * Jgpdh[cell] / (KNADHmPDH[cell] + NADHm[cell] / NADm[cell]);

        Jdh[cell] = vdh[cell] * cam[cell] / ((cam[cell] + kCaDH[cell]) * (KNADHmDH[cell] + NADHm[cell] / NADm[cell]));

        JHleak[cell] = p17[cell] * PSIm[cell] - p18[cell];

        JHres[cell] = p8[cell] * NADHm[cell] / ((p9[cell] + NADHm[cell]) * (1.0 + exp((PSIm[cell] - p10[cell]) / p11[cell])));

        JHatp[cell] = 3.0 * JF1F0[cell];

        cpl[cell] = 0.0;
        cpl_F6P[cell] = 0.0;
        cpl_FBP[cell] = 0.0;

        for (int cell_n = 0; cell_n < neighbours[cell].size(); cell_n++)
        {
            cpl[cell] = cpl[cell] + K * c_w0[cell][neighbours[cell][cell_n]] * (V[cell] - V[neighbours[cell][cell_n]]);

            cpl_F6P[cell] = cpl_F6P[cell] + Km_F6P * c_w0[cell][neighbours[cell][cell_n]] * (F6P[cell] - F6P[neighbours[cell][cell_n]]);

            cpl_FBP[cell] = cpl_FBP[cell] + Km_FBP * c_w0[cell][neighbours[cell][cell_n]] * (FBP[cell] - FBP[neighbours[cell][cell_n]]);

        }

    }
}

void RK2(void) {

    for (int cell = 0; cell < SIZE; cell++) {

        temp_val[cell][0] = V[cell];
        temp_val[cell][1] = n[cell];
        temp_val[cell][2] = c[cell];
        temp_val[cell][3] = cer[cell];
        temp_val[cell][4] = cam[cell];

        temp_val[cell][5] = ADP[cell];
        temp_val[cell][6] = F6P[cell];
        temp_val[cell][7] = FBP[cell];
        temp_val[cell][8] = ADPm[cell];
        temp_val[cell][9] = NADHm[cell];
        temp_val[cell][10] = PSIm[cell];
    }

    equations();

    for (int cell = 0; cell < SIZE; cell++) {

        K1[cell][0] = (-(Ica[cell] + Ik[cell] + Ikca[cell] + Ikatp[cell] + cpl[cell]) / cm[cell]);
        K1[cell][1] = (-(n[cell] - n_inf[cell]) / taun[cell]);
        K1[cell][2] = (fca[cell] * (Jmem[cell] - Jm[cell] / sigmam[cell] - Jer[cell]));
        K1[cell][3] = (fca[cell] * sigmaer[cell] * Jer[cell]);
        K1[cell][4] = (fca[cell] * Jm[cell]);

        K1[cell][5] = (Jhyd[cell] - Jant[cell] / sigmam[cell]);
        K1[cell][6] = (0.3 * (Jgk[cell] - Jpfk[cell])) - cpl_F6P[cell];
        K1[cell][7] = (Jpfk[cell] - Jpdh[cell] / (sigmam[cell] * 2.0)) - cpl_FBP[cell];
        K1[cell][8] = (Jant[cell] - JF1F0[cell]);
        K1[cell][9] = (Jpdh[cell] + Jdh[cell] - J0[cell]);
        K1[cell][10] = ((JHres[cell] - JHatp[cell] - Jant[cell] - JHleak[cell] - JNaCa[cell] - 2.0 * Juni[cell]) / Cmito[cell]);
    }

    for (int cell = 0; cell < SIZE; cell++) {

        V[cell] = V[cell] + dt * K1[cell][0];
        n[cell] = n[cell] + dt * K1[cell][1];
        c[cell] = c[cell] + dt * K1[cell][2];
        cer[cell] = cer[cell] + dt * K1[cell][3];
        cam[cell] = cam[cell] + dt * K1[cell][4];

        ADP[cell] = ADP[cell] + dt * K1[cell][5];
        F6P[cell] = F6P[cell] + dt * K1[cell][6];
        FBP[cell] = FBP[cell] + dt * K1[cell][7];
        ADPm[cell] = ADPm[cell] + dt * K1[cell][8];
        NADHm[cell] = NADHm[cell] + dt * K1[cell][9];
        PSIm[cell] = PSIm[cell] + dt * K1[cell][10];
    }

    equations();

    for (int cell = 0; cell < SIZE; cell++) {

        K2[cell][0] = (-(Ica[cell] + Ik[cell] + Ikca[cell] + Ikatp[cell] + cpl[cell]) / cm[cell]);
        K2[cell][1] = (-(n[cell] - n_inf[cell]) / taun[cell]);
        K2[cell][2] = (fca[cell] * (Jmem[cell] - Jm[cell] / sigmam[cell] - Jer[cell]));
        K2[cell][3] = (fca[cell] * sigmaer[cell] * Jer[cell]);
        K2[cell][4] = (fca[cell] * Jm[cell]);

        K2[cell][5] = (Jhyd[cell] - Jant[cell] / sigmam[cell]);
        K2[cell][6] = (0.3 * (Jgk[cell] - Jpfk[cell])) - cpl_F6P[cell];
        K2[cell][7] = (Jpfk[cell] - Jpdh[cell] / (sigmam[cell] * 2.0)) - cpl_FBP[cell];
        K2[cell][8] = (Jant[cell] - JF1F0[cell]);
        K2[cell][9] = (Jpdh[cell] + Jdh[cell] - J0[cell]);
        K2[cell][10] = ((JHres[cell] - JHatp[cell] - Jant[cell] - JHleak[cell] - JNaCa[cell] - 2.0 * Juni[cell]) / Cmito[cell]);

    }

    for (int cell = 0; cell < SIZE; cell++) {

        temp_val[cell][0] = temp_val[cell][0] + dt * (K1[cell][0] + K2[cell][0]) / 2.0;
        temp_val[cell][1] = temp_val[cell][1] + dt * (K1[cell][1] + K2[cell][1]) / 2.0;
        temp_val[cell][2] = temp_val[cell][2] + dt * (K1[cell][2] + K2[cell][2]) / 2.0;
        temp_val[cell][3] = temp_val[cell][3] + dt * (K1[cell][3] + K2[cell][3]) / 2.0;
        temp_val[cell][4] = temp_val[cell][4] + dt * (K1[cell][4] + K2[cell][4]) / 2.0;

        temp_val[cell][5] = temp_val[cell][5] + dt * (K1[cell][5] + K2[cell][5]) / 2.0;
        temp_val[cell][6] = temp_val[cell][6] + dt * (K1[cell][6] + K2[cell][6]) / 2.0;
        temp_val[cell][7] = temp_val[cell][7] + dt * (K1[cell][7] + K2[cell][7]) / 2.0;
        temp_val[cell][8] = temp_val[cell][8] + dt * (K1[cell][8] + K2[cell][8]) / 2.0;
        temp_val[cell][9] = temp_val[cell][9] + dt * (K1[cell][9] + K2[cell][9]) / 2.0;
        temp_val[cell][10] = temp_val[cell][10] + dt * (K1[cell][10] + K2[cell][10]) / 2.0;
    }

    for (int cell = 0; cell < SIZE; cell++) {

        V[cell] = temp_val[cell][0];
        n[cell] = temp_val[cell][1];
        c[cell] = temp_val[cell][2];
        cer[cell] = temp_val[cell][3];
        cam[cell] = temp_val[cell][4];

        ADP[cell] = temp_val[cell][5];
        F6P[cell] = temp_val[cell][6];
        FBP[cell] = temp_val[cell][7];
        ADPm[cell] = temp_val[cell][8];
        NADHm[cell] = temp_val[cell][9];
        PSIm[cell] = temp_val[cell][10];
    }
}

void random_geo_network(void) {

    for (int i = 0; i < SIZE; i++)
    {
        for (int j = 0; j < SIZE; j++)
        {
            e[i][j] = 0;
        }
    }

    double xkk, ykk, dxy, dr1;
    int ok1;

    for (int i = 0; i < SIZE; i++)
    {
        xkk = randd();
        ykk = randd();
        ok1 = 1;
        for (int j = 0; j < i; j++)
        {
            dxy = sqrt((xk[j] - xkk) * (xk[j] - xkk) + (yk[j] - ykk) * (yk[j] - ykk));
            if (dxy < (0.75 / (sqrt((double)SIZE))))
            {
                ok1 = 0;
            }
        }
        if (ok1 > 0)
        {
            xk[i] = xkk;
            yk[i] = ykk;
        }
        else
        {
            i = i - 1;
        }
    }

    for (int i = 0; i < SIZE; i++)
    {
        for (int j = i + 1; j < SIZE; j++)
        {
            dr1 = sqrt((xk[i] - xk[j]) * (xk[i] - xk[j]) + (yk[i] - yk[j]) * (yk[i] - yk[j]));
            if (dr1 < Rpov1)
            {
                e[i][j] = 1;
                e[j][i] = e[i][j];
            }

        }

    }

    for (int i = 0; i < SIZE; i++) {
        for (int j = 0; j < SIZE; j++) {
            c_w0[i][j] = 0.0;
        }
    }

    out1 = fopen("network_connections.dat", "w");
    fprintf(out1, "i j xi yi xj yj weight\n");
    double weight = 0.0;
    for (int i = 0; i < SIZE; i++) {
        for (int j = i + 1; j < SIZE; j++) {
            if (e[i][j] > 0) {
                weight = -log(randd()) / 1.0;
                c_w0[i][j] = weight;
                c_w0[j][i] = weight;
                fprintf(out1, "%i %i %.4lf %.4lf %.4lf %.4lf %.5lf\n", i, j, xk[i], yk[i], xk[j], yk[j], c_w0[i][j]);

            }
        }
    }
    fclose(out1);

    out1 = fopen("cell_coordinates.dat", "w");
    for (int i = 0; i < SIZE; i++) {
        fprintf(out1, "%.4lf %.4lf\n", xk[i], yk[i]);
    }
    fclose(out1);

}

void spatially_reorder_gkatp(void) {

    const double ell =
        SPATIAL_CORRELATION_LENGTH_FACTOR * Rpov1;

    if (ell <= 0.0) {
        fprintf(stderr,
            "SPATIAL_CORRELATION_LENGTH_FACTOR must be positive.\n");
        exit(EXIT_FAILURE);
    }

    std::mt19937 spatial_rng(SPATIAL_FIELD_SEED);
    std::uniform_real_distribution<double> random_noise(-1.0, 1.0);

    std::vector<double> noise(SIZE);
    std::vector<double> spatial_score(SIZE, 0.0);
    std::vector<double> sorted_gkatp(SIZE);
    std::vector<int> cell_order(SIZE);

    for (int i = 0; i < SIZE; i++) {
        noise[i] = random_noise(spatial_rng);
        sorted_gkatp[i] = gkatpbar[i];
        cell_order[i] = i;
    }

    for (int i = 0; i < SIZE; i++) {

        double weighted_sum = 0.0;
        double weight_sum = 0.0;

        for (int j = 0; j < SIZE; j++) {

            const double dx = xk[i] - xk[j];
            const double dy = yk[i] - yk[j];
            const double distance_squared =
                dx * dx + dy * dy;

            const double weight = exp(
                -distance_squared / (2.0 * ell * ell)
            );

            weighted_sum += weight * noise[j];
            weight_sum += weight;
        }

        spatial_score[i] = weighted_sum / weight_sum;
    }

    std::sort(
        sorted_gkatp.begin(),
        sorted_gkatp.end()
    );

    std::sort(
        cell_order.begin(),
        cell_order.end(),
        [&spatial_score](int a, int b) {
            return spatial_score[a] < spatial_score[b];
        }
    );

    for (int rank = 0; rank < SIZE; rank++) {
        const int cell = cell_order[rank];
        gkatpbar[cell] = sorted_gkatp[rank];
    }
}

void degree_count(void) {
    max_degree = 0;
    min_degree = 200000;
    int temp[maxSIZE];

    for (int i = 0; i < SIZE; i++) {
        degree[i] = 0;
        for (int j = 0; j < SIZE; j++) {
            if ((i != j) && (e[i][j] == 1))degree[i]++;
        }
        if (degree[i] > max_degree)max_degree = degree[i];
        if (degree[i] < min_degree)min_degree = degree[i];
        temp[i] = degree[i];
    }

    int c = 0;
    int cc = 0;
    int ok;
    int n;
    while (true) {
        ok = 0;
        for (n = 0; n < SIZE; n++) {
            if (temp[n] == min_degree + c) {
                vozli_po_degree[cc] = n;
                temp[n] += 10000;
                ok = 1;
                cc++;
                break;
            }
        }
        if (ok == 0)c += 1;
        if (min_degree + c > max_degree)break;
    }

    for (int i = 0; i < SIZE; i++) {
        std::vector<int> v;
        for (int j = 0; j < SIZE; j++) {
            if ((i != j) && (e[i][j] == 1))v.push_back(j);
        }
        neighbours.push_back(v);
        for (int j = 0; j < v.size(); j++) {
        }
    }

    double temp_c[maxSIZE] = { 0 };
    for (int i = 0; i < SIZE; i++) {
        for (int j = 0; j < neighbours[i].size(); j++) {
            temp_c[i] += c_w0[i][neighbours[i][j]];

        }
    }

    double max_c = 10000.0;
    int current;
    std::vector<int> sorted;
    int count = 0;
    while (true) {

        for (n = 0; n < SIZE; n++) {
            if ((std::count(sorted.begin(), sorted.end(), n)) == false) {
                if (temp_c[n] < max_c) {
                    max_c = temp_c[n];
                    current = n;
                }
            }

        }
        sorted.push_back(current);
        max_c = 1000.0;
        vozli_po_connectivity[count] = current;
        count++;
        if (count == SIZE)break;
    }

}

void seed(long seed)
{
    ksz_num[0] = (long)fmod(16807.0 * (double)seed, 2147483647.0);
    for (ksz_i = 1; ksz_i < 256; ksz_i++)
    {
        ksz_num[ksz_i] = (long)fmod(16807.0 * (double)ksz_num[ksz_i - 1], 2147483647.0);
    }
}

long randl(long num)
{
    ksz_i = ++ksz_i & 255;
    ksz_num[ksz_i] = ksz_num[(ksz_i - 103) & 255] ^ ksz_num[(ksz_i - 250) & 255];
    ksz_i = ++ksz_i & 255;
    ksz_num[ksz_i] = ksz_num[(ksz_i - 30) & 255] ^ ksz_num[(ksz_i - 127) & 255];
    return(ksz_num[ksz_i] % num);
}

double randd(void)
{
    ksz_i = ++ksz_i & 255;
    ksz_num[ksz_i] = ksz_num[(ksz_i - 103) & 255] ^ ksz_num[(ksz_i - 250) & 255];
    ksz_i = ++ksz_i & 255;
    ksz_num[ksz_i] = ksz_num[(ksz_i - 30) & 255] ^ ksz_num[(ksz_i - 127) & 255];
    return((double)ksz_num[ksz_i] / RANKSZ_MAX);
}

double gasdev(void)
{
    static int iset = 0;
    static double gset;

    if (iset == 0)
    {
        do
        {
            v1 = (float)(2.0 * randd() - 1.0);
            v2 = (float)(2.0 * randd() - 1.0);
            rsq = v1 * v1 + v2 * v2;
        } while (rsq >= 1.0 || rsq == 0.0);
        fac = (float)(sqrt(-2.0 * log(rsq) / rsq));
        gset = v1 * fac;
        iset = 1;
        return v2 * fac;
    }
    else
    {
        iset = 0;
        return gset;
    }
}
