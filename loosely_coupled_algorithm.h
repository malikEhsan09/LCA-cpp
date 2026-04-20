#ifndef LOOSELY_COUPLED_ALGORITHM_H
#define LOOSELY_COUPLED_ALGORITHM_H

#include <cmath>
#include <cstring> // for memcpy
#include "matrix.h"

class LOOSELY_COUPLED_ALGORITHM
{
public:
    double P[15][15];

    struct Config
    {
        double init_att_unc; // rad
        double init_vel_unc; // m/s
        double init_pos_unc; // m
        double init_b_a_unc; // m/s^2
        double init_b_g_unc; // rad/s

        double gyro_noise_PSD;  // (rad/s)^2 / Hz
        double accel_noise_PSD; // (m/s^2)^2 / Hz
        double accel_bias_PSD;  // (m/s^2)^2 / Hz (random walk)
        double gyro_bias_PSD;   // (rad/s)^2 / Hz

        double pos_meas_SD; // m
        double vel_meas_SD; // m/s
    };

    LOOSELY_COUPLED_ALGORITHM(const Config &cfg, const float lever_arm[3])
        : config(cfg)
    {
        memcpy(l_ba_b, lever_arm, 3 * sizeof(float));
        for (int i = 0; i < 15; i++)
            x[i] = 0.0;
    }

    void initializeP()
    {
        for (int i = 0; i < 15; i++)
            for (int j = 0; j < 15; j++)
                P[i][j] = 0.0;

        for (int i = 0; i < 3; i++)
            P[i][i] = config.init_att_unc * config.init_att_unc;
        for (int i = 3; i < 6; i++)
            P[i][i] = config.init_vel_unc * config.init_vel_unc;
        for (int i = 6; i < 9; i++)
            P[i][i] = config.init_pos_unc * config.init_pos_unc;
        for (int i = 9; i < 12; i++)
            P[i][i] = config.init_b_a_unc * config.init_b_a_unc;
        for (int i = 12; i < 15; i++)
            P[i][i] = config.init_b_g_unc * config.init_b_g_unc;
    }

    void setInitialBiases(const float biases[6])
    {
        // Not used, kept for interface compatibility
    }

    void update(const double gnss_r_eb_e[3], const float gnss_v_eb_e[3],
                double tor_s,
                const float f_ib_b[3], const float omega_ib_b[3],
                double ins_r_eb_e[3], float ins_v_eb_e[3], float ins_C_b_e[3][3],
                float ins_biases[6],
                double ins_L_b)
    {
        propagate_P_matrix(tor_s, f_ib_b, ins_C_b_e, ins_r_eb_e, ins_L_b);
        measurement_update(gnss_r_eb_e, gnss_v_eb_e, omega_ib_b,
                           ins_r_eb_e, ins_v_eb_e, ins_C_b_e, ins_biases);
    }

    void propagate_P_matrix(double tor_s,
                            const float f_ib_b[3],
                            const float ins_C_b_e[3][3],
                            const double ins_r_eb_e[3],
                            double ins_L_b)
    {
        // Initialize Phi as identity
        for (int i = 0; i < 15; i++)
            for (int j = 0; j < 15; j++)
                Phi[i][j] = (i == j) ? 1.0 : 0.0;

        double Omega_ie[3][3] = {
            {0.0, -omega_ie, 0.0},
            {omega_ie, 0.0, 0.0},
            {0.0, 0.0, 0.0}};

        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                Phi[i][j] -= Omega_ie[i][j] * tor_s;

        double C_b_e_d[3][3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                C_b_e_d[i][j] = ins_C_b_e[i][j];

        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                Phi[i][j + 12] = C_b_e_d[i][j] * tor_s;

        float f_ib_e[3];
        mat.MATRIX_VECTOR(3, 3, f_ib_e, &ins_C_b_e[0][0], f_ib_b);
        double f_ib_e_d[3] = {f_ib_e[0], f_ib_e[1], f_ib_e[2]};
        double skew_f[3][3];
        MATRIX::skewSymmetric(f_ib_e_d, skew_f);
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                Phi[i + 3][j] = -tor_s * skew_f[i][j];

        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                Phi[i + 3][j + 3] -= 2.0 * Omega_ie[i][j] * tor_s;

        double r_norm = sqrt(ins_r_eb_e[0] * ins_r_eb_e[0] +
                             ins_r_eb_e[1] * ins_r_eb_e[1] +
                             ins_r_eb_e[2] * ins_r_eb_e[2]);
        double grav[3];
        gravityECEF(ins_r_eb_e, grav);
        double r_unit[3] = {ins_r_eb_e[0] / r_norm,
                            ins_r_eb_e[1] / r_norm,
                            ins_r_eb_e[2] / r_norm};
        double R_geocentric = geocentricRadius(ins_L_b);
        double scale = -2.0 * tor_s / R_geocentric;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                Phi[i + 3][j + 6] = scale * grav[i] * r_unit[j];

        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                Phi[i + 3][j + 9] = C_b_e_d[i][j] * tor_s;

        for (int i = 0; i < 3; i++)
            Phi[i + 6][i + 3] = tor_s;

        // System noise covariance Q
        double Q[15][15] = {{0}};
        for (int i = 0; i < 3; i++)
            Q[i][i] = config.gyro_noise_PSD * tor_s;
        for (int i = 3; i < 6; i++)
            Q[i][i] = config.accel_noise_PSD * tor_s;
        for (int i = 9; i < 12; i++)
            Q[i][i] = config.accel_bias_PSD * tor_s;
        for (int i = 12; i < 15; i++)
            Q[i][i] = config.gyro_bias_PSD * tor_s;

        // Propagate covariance: P = Phi * (P + 0.5*Q) * Phi^T + 0.5*Q
        double P_plus_halfQ[15][15];
        for (int i = 0; i < 15; i++)
            for (int j = 0; j < 15; j++)
                P_plus_halfQ[i][j] = P[i][j] + 0.5 * Q[i][j];

        double P_temp[15][15];
        MATRIX::MATRIX_MULTIPLY(15, 15, 15,
                                (const double *)Phi,
                                (const double *)P_plus_halfQ,
                                (double *)P_temp);

        double PhiT[15][15];
        MATRIX::TRANSPOSE(15, 15, (const double *)Phi, (double *)PhiT);

        double P_new[15][15];
        MATRIX::MATRIX_MULTIPLY(15, 15, 15,
                                (const double *)P_temp,
                                (const double *)PhiT,
                                (double *)P_new);

        for (int i = 0; i < 15; i++)
            for (int j = 0; j < 15; j++)
                P_new[i][j] += 0.5 * Q[i][j];

        memcpy(P, P_new, 15 * 15 * sizeof(double));
    }

    void measurement_update(const double gnss_r_eb_e[3], const float gnss_v_eb_e[3],
                            const float omega_ib_b[3],
                            double ins_r_eb_e[3], float ins_v_eb_e[3], float ins_C_b_e[3][3],
                            float ins_biases[6])
    {
        // Measurement matrix H (6x15)
        double H[6][15] = {{0}};
        for (int i = 0; i < 3; i++)
            H[i][i + 6] = -1.0;
        for (int i = 0; i < 3; i++)
            H[i + 3][i + 3] = -1.0;

        // Measurement noise R (6x6)
        double R[6][6] = {{0}};
        for (int i = 0; i < 3; i++)
            R[i][i] = config.pos_meas_SD * config.pos_meas_SD;
        for (int i = 3; i < 6; i++)
            R[i][i] = config.vel_meas_SD * config.vel_meas_SD;

        // Kalman gain
        double HT[15][6];
        MATRIX::TRANSPOSE(6, 15, (const double *)H, (double *)HT);

        double P_HT[15][6];
        MATRIX::MATRIX_MULTIPLY(15, 15, 6,
                                (const double *)P,
                                (const double *)HT,
                                (double *)P_HT);

        double H_P_HT[6][6];
        MATRIX::MATRIX_MULTIPLY(6, 15, 6,
                                (const double *)H,
                                (const double *)P_HT,
                                (double *)H_P_HT);

        double S[6][6];
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++)
                S[i][j] = H_P_HT[i][j] + R[i][j];

        double S_inv[6][6];
        MATRIX::invert6x6(S, S_inv);

        double K[15][6];
        MATRIX::MATRIX_MULTIPLY(15, 6, 6,
                                (const double *)P_HT,
                                (const double *)S_inv,
                                (double *)K);

        // Lever arm corrections
        float l_ba_b_float[3] = {l_ba_b[0], l_ba_b[1], l_ba_b[2]};
        float C_l[3];
        mat.MATRIX_VECTOR(3, 3, C_l, &ins_C_b_e[0][0], l_ba_b_float);

        float omega_cross_l[3];
        MATRIX::cross3(omega_ib_b, l_ba_b_float, omega_cross_l);

        float C_omega_cross[3];
        mat.MATRIX_VECTOR(3, 3, C_omega_cross, &ins_C_b_e[0][0], omega_cross_l);

        float Omega_C_l[3];
        float Omega_ie_float[3][3] = {
            {0.0f, -float(omega_ie), 0.0f},
            {float(omega_ie), 0.0f, 0.0f},
            {0.0f, 0.0f, 0.0f}};
        mat.MATRIX_VECTOR(3, 3, Omega_C_l, &Omega_ie_float[0][0], C_l);

        float vel_correction[3];
        for (int i = 0; i < 3; i++)
            vel_correction[i] = -C_omega_cross[i] + Omega_C_l[i];

        double delta_z[6];
        for (int i = 0; i < 3; i++)
        {
            delta_z[i] = gnss_r_eb_e[i] - ins_r_eb_e[i] - C_l[i];
            delta_z[i + 3] = gnss_v_eb_e[i] - ins_v_eb_e[i] - vel_correction[i];
        }

        // State update
        double x_new[15] = {0};
        for (int i = 0; i < 15; i++)
            for (int j = 0; j < 6; j++)
                x_new[i] += K[i][j] * delta_z[j];

        // Covariance update (Joseph form)
        double KH[15][15];
        MATRIX::MATRIX_MULTIPLY(15, 6, 15,
                                (const double *)K,
                                (const double *)H,
                                (double *)KH);

        double I_minus_KH[15][15];
        for (int i = 0; i < 15; i++)
        {
            for (int j = 0; j < 15; j++)
            {
                I_minus_KH[i][j] = -KH[i][j];
                if (i == j)
                    I_minus_KH[i][j] += 1.0;
            }
        }

        double P_new[15][15];
        MATRIX::MATRIX_MULTIPLY(15, 15, 15,
                                (const double *)I_minus_KH,
                                (const double *)P,
                                (double *)P_new);
        memcpy(P, P_new, 15 * 15 * sizeof(double));

        // Apply corrections to INS states (closed loop)
        double skew_att[3][3];
        MATRIX::skewSymmetric(x_new, skew_att);

        float delta_C[3][3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                delta_C[i][j] = (i == j ? 1.0f : 0.0f) - (float)skew_att[i][j];

        float C_new[3][3];
        mat.MATRIX_MULTIPLY(3, 3, 3, &delta_C[0][0], &ins_C_b_e[0][0], &C_new[0][0]);
        memcpy(ins_C_b_e, C_new, 9 * sizeof(float));

        for (int i = 0; i < 3; i++)
            ins_v_eb_e[i] -= (float)x_new[i + 3];
        for (int i = 0; i < 3; i++)
            ins_r_eb_e[i] -= x_new[i + 6];
        for (int i = 0; i < 6; i++)
            ins_biases[i] += (float)x_new[i + 9];

        // Reset error state
        for (int i = 0; i < 15; i++)
            x[i] = 0.0;
    }

private:
    Config config;
    float l_ba_b[3];
    double x[15];
    double Phi[15][15];

    static constexpr double omega_ie = 7.292115E-5;
    static constexpr double R_0 = 6378137.0;
    static constexpr double e = 0.0818191908425;
    static constexpr double mu = 3.986004418E14;
    static constexpr double J_2 = 1.082627E-3;

    MATRIX mat; // for float matrix operations

    void gravityECEF(const double r_eb_e[3], double g[3]) const
    {
        double mag_r = sqrt(r_eb_e[0] * r_eb_e[0] + r_eb_e[1] * r_eb_e[1] + r_eb_e[2] * r_eb_e[2]);
        if (mag_r == 0.0)
        {
            g[0] = g[1] = g[2] = 0.0;
            return;
        }
        double z_scale = 5.0 * (r_eb_e[2] / mag_r) * (r_eb_e[2] / mag_r);
        double tmp = -mu / (mag_r * mag_r * mag_r);
        double tmp2 = 1.5 * J_2 * (R_0 / mag_r) * (R_0 / mag_r);
        double gamma[3];
        gamma[0] = tmp * (r_eb_e[0] + tmp2 * (1.0 - z_scale) * r_eb_e[0]);
        gamma[1] = tmp * (r_eb_e[1] + tmp2 * (1.0 - z_scale) * r_eb_e[1]);
        gamma[2] = tmp * (r_eb_e[2] + tmp2 * (3.0 - z_scale) * r_eb_e[2]);
        g[0] = gamma[0] + omega_ie * omega_ie * r_eb_e[0];
        g[1] = gamma[1] + omega_ie * omega_ie * r_eb_e[1];
        g[2] = gamma[2];
    }

    double geocentricRadius(double L_b) const
    {
        double sin_lat = sin(L_b);
        double R_E = R_0 / sqrt(1.0 - (e * sin_lat) * (e * sin_lat));
        double term = sqrt(cos(L_b) * cos(L_b) + (1.0 - e * e) * (1.0 - e * e) * sin_lat * sin_lat);
        return R_E * term;
    }
};

#endif // LOOSELY_COUPLED_ALGORITHM_H