#ifndef INS_MECHANIZATION_H
#define INS_MECHANIZATION_H

#include <cmath>
#include "matrix.h"

MATRIX mat;

class INS_MECHANIZATION
{
private:
    double omega_ie = 7.292115E-5;     // Earth rotation rate (rad/s)
    double R_0 = 6378137.0;             // WGS84 Equatorial radius in meters
    double mu = 3.986004418E14;         // WGS84 Earth gravitational constant (m^3 s^-2)
    double J_2 = 1.082627E-3;           // WGS84 Earth's second gravitational constant

    void Rodrigues_Update(float C_new_old[3][3],
                          float Alpha_ib_b[3][3],
                          float mag_alpha)
    {
        float I[3][3] = {
            {1, 0, 0},
            {0, 1, 0},
            {0, 0, 1}};

        float Alpha2[3][3]; // Alpha^2
        float term1[3][3];
        float term2[3][3];

        // Compute Alpha^2
        mat.MATRIX_MULTIPLY(3, 3, 3,
                            &Alpha_ib_b[0][0],
                            &Alpha_ib_b[0][0],
                            &Alpha2[0][0]);

        if (mag_alpha > 1e-8f)
        {
            float A = sinf(mag_alpha) / mag_alpha;
            float B = (1.0f - cosf(mag_alpha)) / (mag_alpha * mag_alpha);

            // term1 = A * Alpha_ib_b
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    term1[i][j] = A * Alpha_ib_b[i][j];

            // term2 = B * Alpha2
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    term2[i][j] = B * Alpha2[i][j];
        }
        else
        {
            float A = 1.0f - (mag_alpha * mag_alpha) / 6.0f;
            float B = 0.5f - (mag_alpha * mag_alpha) / 24.0f;

            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    term1[i][j] = A * Alpha_ib_b[i][j];

            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    term2[i][j] = B * Alpha2[i][j];
        }

        // C_new_old = I + term1 + term2
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                C_new_old[i][j] = I[i][j] + term1[i][j] + term2[i][j];
    }

    void Gravity_ECEF(double g[3], const double r_eb_e[3])
    {
        double mag_r = sqrt(r_eb_e[0] * r_eb_e[0] +
                            r_eb_e[1] * r_eb_e[1] +
                            r_eb_e[2] * r_eb_e[2]);

        if (mag_r == 0.0)
        {
            g[0] = 0.0;
            g[1] = 0.0;
            g[2] = 0.0;
            return;
        }

        double z_scale = 5.0 * (r_eb_e[2] / mag_r) * (r_eb_e[2] / mag_r);
        double gamma[3];
        double tmp = -mu / (mag_r * mag_r * mag_r);
        double tmp2 = 1.5 * J_2 * (R_0 / mag_r) * (R_0 / mag_r);

        gamma[0] = tmp * (r_eb_e[0] + tmp2 * (1.0 - z_scale) * r_eb_e[0]);
        gamma[1] = tmp * (r_eb_e[1] + tmp2 * (1.0 - z_scale) * r_eb_e[1]);
        gamma[2] = tmp * (r_eb_e[2] + tmp2 * (3.0 - z_scale) * r_eb_e[2]);

        g[0] = gamma[0] + omega_ie * omega_ie * r_eb_e[0];
        g[1] = gamma[1] + omega_ie * omega_ie * r_eb_e[1];
        g[2] = gamma[2];
    }

public:
    void ECEF_Nav_Eq(double r_eb_e[3], float v_eb_e[3], float C_b_e[3][3],
                     float tor_i,
                     const double old_r_eb_e[3], const float old_v_eb_e[3], const float old_C_b_e[3][3],
                     const float f_ib_b[3], const float omega_ib_b[3])
    {
        // Earth rotation over the update interval (2.145)
        double alpha_ie = omega_ie * tor_i;

        float C_Earth[3][3] = {
            { (float)cos(alpha_ie), (float)sin(alpha_ie), 0.0f },
            { (float)-sin(alpha_ie), (float)cos(alpha_ie), 0.0f },
            { 0.0f, 0.0f, 1.0f }
        };

        // Attitude increment vector and skew‑symmetric matrix
        float alpha_ib_b[3] = {
            omega_ib_b[0] * tor_i,
            omega_ib_b[1] * tor_i,
            omega_ib_b[2] * tor_i
        };
        float mag_alpha = sqrtf(alpha_ib_b[0] * alpha_ib_b[0] +
                                alpha_ib_b[1] * alpha_ib_b[1] +
                                alpha_ib_b[2] * alpha_ib_b[2]);

        float Alpha_ib_b[3][3] = {
            { 0.0f,           -alpha_ib_b[2],  alpha_ib_b[1] },
            { alpha_ib_b[2],   0.0f,           -alpha_ib_b[0] },
            { -alpha_ib_b[1],  alpha_ib_b[0],  0.0f }
        };

        // Obtain C_new_old using Rodrigues' formula
        float C_new_old[3][3];
        Rodrigues_Update(C_new_old, Alpha_ib_b, mag_alpha);

        // Update attitude (5.75)
        float temp[3][3];
        mat.MATRIX_MULTIPLY(3, 3, 3, &old_C_b_e[0][0], &C_new_old[0][0], &temp[0][0]);
        mat.MATRIX_MULTIPLY(3, 3, 3, &C_Earth[0][0], &temp[0][0], &C_b_e[0][0]);

        // Average body‑to‑ECEF transformation matrix over the interval (5.84)
        float Alpha2[3][3];
        mat.MATRIX_MULTIPLY(3, 3, 3, &Alpha_ib_b[0][0], &Alpha_ib_b[0][0], &Alpha2[0][0]);

        float term1[3][3], term2[3][3], M[3][3];
        float I[3][3] = {{1,0,0},{0,1,0},{0,0,1}};

        if (mag_alpha > 1e-8f)
        {
            float A = (1.0f - cosf(mag_alpha)) / (mag_alpha * mag_alpha);
            float B = (1.0f - sinf(mag_alpha) / mag_alpha) / (mag_alpha * mag_alpha);
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) term1[i][j] = A * Alpha_ib_b[i][j];
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) term2[i][j] = B * Alpha2[i][j];
        }
        else
        {
            float A = 1.0f - (mag_alpha * mag_alpha) / 6.0f;
            float B = 0.5f - (mag_alpha * mag_alpha) / 24.0f;
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) term1[i][j] = A * Alpha_ib_b[i][j];
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) term2[i][j] = B * Alpha2[i][j];
        }
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) M[i][j] = I[i][j] + term1[i][j] + term2[i][j];

        float ave_C_b_e[3][3];
        mat.MATRIX_MULTIPLY(3, 3, 3, &old_C_b_e[0][0], &M[0][0], &ave_C_b_e[0][0]);

        // Correction term (5.84) – 0.5 * skew(alpha_ie) * old_C_b_e * tor_i
        float Skew_ie[3][3] = {
            { 0.0f,       (float)-alpha_ie, 0.0f },
            { (float)alpha_ie, 0.0f,       0.0f },
            { 0.0f,       0.0f,             0.0f }
        };
        float temp2[3][3];
        mat.MATRIX_MULTIPLY(3, 3, 3, &Skew_ie[0][0], &old_C_b_e[0][0], &temp2[0][0]);
        float factor = -0.5f * tor_i;
        for (int i=0;i<3;i++)
            for (int j=0;j<3;j++)
                ave_C_b_e[i][j] += factor * temp2[i][j];

        // Transform specific force to ECEF frame (5.85)
        float f_ib_e[3];
        mat.MATRIX_VECTOR(3, 3, f_ib_e, &ave_C_b_e[0][0], f_ib_b);

        // Gravity at old position
        double grav[3];
        Gravity_ECEF(grav, old_r_eb_e);

        // Coriolis terms (using double for intermediate sums to preserve precision in velocity update)
        double Omega_ie[3][3] = {
            { 0.0,           -omega_ie,  0.0 },
            {  omega_ie,      0.0,       0.0 },
            { 0.0,            0.0,       0.0 }
        };

        // First velocity predictor (using double for accumulation)
        double coriolis_old[3];
        // coriolis_old = Omega_ie * old_v_eb_e (old_v_eb_e is float, cast to double)
        coriolis_old[0] = Omega_ie[0][0]*old_v_eb_e[0] + Omega_ie[0][1]*old_v_eb_e[1] + Omega_ie[0][2]*old_v_eb_e[2];
        coriolis_old[1] = Omega_ie[1][0]*old_v_eb_e[0] + Omega_ie[1][1]*old_v_eb_e[1] + Omega_ie[1][2]*old_v_eb_e[2];
        coriolis_old[2] = Omega_ie[2][0]*old_v_eb_e[0] + Omega_ie[2][1]*old_v_eb_e[1] + Omega_ie[2][2]*old_v_eb_e[2];

        double accel[3];
        for (int i=0;i<3;i++)
            accel[i] = f_ib_e[i] + grav[i] - 2.0 * coriolis_old[i];

        double v_eb_e_pred[3];
        for (int i=0;i<3;i++)
            v_eb_e_pred[i] = old_v_eb_e[i] + tor_i * accel[i];

        double v_sum[3];
        for (int i=0;i<3;i++)
            v_sum[i] = old_v_eb_e[i] + v_eb_e_pred[i];

        double coriolis_avg[3];
        coriolis_avg[0] = Omega_ie[0][0]*v_sum[0] + Omega_ie[0][1]*v_sum[1] + Omega_ie[0][2]*v_sum[2];
        coriolis_avg[1] = Omega_ie[1][0]*v_sum[0] + Omega_ie[1][1]*v_sum[1] + Omega_ie[1][2]*v_sum[2];
        coriolis_avg[2] = Omega_ie[2][0]*v_sum[0] + Omega_ie[2][1]*v_sum[1] + Omega_ie[2][2]*v_sum[2];

        for (int i=0;i<3;i++)
            accel[i] = f_ib_e[i] + grav[i] - coriolis_avg[i];

        double v_eb_e_new[3];
        for (int i=0;i<3;i++)
            v_eb_e_new[i] = old_v_eb_e[i] + tor_i * accel[i];

        // Store velocity back as float
        for (int i=0;i<3;i++)
            v_eb_e[i] = (float)v_eb_e_new[i];

        // Update position using trapezoidal integration (double precision)
        for (int i=0;i<3;i++)
            r_eb_e[i] = old_r_eb_e[i] + 0.5 * tor_i * (v_eb_e_new[i] + old_v_eb_e[i]);
    }
};

#endif