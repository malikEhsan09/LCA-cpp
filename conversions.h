#ifndef CONVERSIONS_H
#define CONVERSIONS_H

#include <cmath>
#include "matrix.h"

MATRIX matrix;

class CONVERSIONS
{
private:
    double R_0 = 6378137.0;     // WGS84 Equatorial radius in meters
    double e = 0.0818191908425; // WGS84 eccentricity

public:
    void Euler2DCM(float C[3][3], float phi, float theta, float psi)
    {
        float sin_phi = sin(phi);
        float cos_phi = cos(phi);
        float sin_theta = sin(theta);
        float cos_theta = cos(theta);
        float sin_psi = sin(psi);
        float cos_psi = cos(psi);

        // Calculate coordinate transformation matrix using (2.22)
        C[0][0] = cos_theta * cos_psi;
        C[0][1] = cos_theta * sin_psi;
        C[0][2] = -sin_theta;
        C[1][0] = -cos_phi * sin_psi + sin_phi * sin_theta * cos_psi;
        C[1][1] = cos_phi * cos_psi + sin_phi * sin_theta * sin_psi;
        C[1][2] = sin_phi * cos_theta;
        C[2][0] = sin_phi * sin_psi + cos_phi * sin_theta * cos_psi;
        C[2][1] = -sin_phi * cos_psi + cos_phi * sin_theta * sin_psi;
        C[2][2] = cos_phi * cos_theta;
    }

    void DCM2Euler(double phi, double theta, double psi, const float C[3][3])
    {
        // Calculate Euler angles using (2.23)
        phi = atan2(C[1][2], C[2][2]); // Roll
        theta = -asin(C[0][2]);        // Pitch
        psi = atan2(C[0][1], C[0][0]); // Yaw
    }

    void NED2ECEF(double r_eb_e[3], float v_eb_e[3], float C_b_e[3][3],
                  double L_b, double lambda_b, double h_b,
                  float v_eb_n[3], float C_b_n[3][3])
    {
        // Calculate transverse radius of curvature using (2.105) – use double for precision
        double sin_lat = sin(L_b);
        double R_E = R_0 / sqrt(1.0 - (e * sin_lat) * (e * sin_lat));

        double cos_lat = cos(L_b);
        double cos_long = cos(lambda_b);
        double sin_long = sin(lambda_b);

        // Convert position using (2.112) – store in double
        r_eb_e[0] = (R_E + h_b) * cos_lat * cos_long;
        r_eb_e[1] = (R_E + h_b) * cos_lat * sin_long;
        r_eb_e[2] = ((1.0 - e * e) * R_E + h_b) * sin_lat;

        // Calculate ECEF to NED coordinate transformation matrix using (2.150)
        // (these matrices remain float because they are used for velocity/attitude)
        float C_e_n[3][3] = {
            {(float)(-sin_lat * cos_long), (float)(-sin_lat * sin_long), (float)cos_lat},
            {(float)(-sin_long), (float)cos_long, 0.0f},
            {(float)(-cos_lat * cos_long), (float)(-cos_lat * sin_long), (float)(-sin_lat)}};

        float C_n_e[3][3];
        matrix.TRANSPOSE(3, 3, &C_e_n[0][0], &C_n_e[0][0]);

        // Transform velocity using (2.73) – velocity remains float
        matrix.MATRIX_VECTOR(3, 3, v_eb_e, &C_n_e[0][0], v_eb_n);

        // Transform attitude using (2.15)
        matrix.MATRIX_MULTIPLY(3, 3, 3, &C_n_e[0][0], &C_b_n[0][0], &C_b_e[0][0]);
    }

    void pv_NED2ECEF(double L_b, double lambda_b, double h_b,
                     float v_eb_n_N, float v_eb_n_E, float v_eb_n_D,
                     double r_eb_e[3], float v_eb_e[3])
    {
        double sin_lat = sin(L_b);
        double cos_lat = cos(L_b);
        double sin_long = sin(lambda_b);
        double cos_long = cos(lambda_b);

        double R_E = R_0 / sqrt(1.0 - (e * sin_lat) * (e * sin_lat));

        r_eb_e[0] = (R_E + h_b) * cos_lat * cos_long;
        r_eb_e[1] = (R_E + h_b) * cos_lat * sin_long;
        r_eb_e[2] = ((1.0 - e * e) * R_E + h_b) * sin_lat;

        float v_n = v_eb_n_N;
        float v_e = v_eb_n_E;
        float v_d = v_eb_n_D;

        float C_e_n[3][3] = {
            {(float)(-sin_lat * cos_long), (float)(-sin_lat * sin_long), (float)cos_lat},
            {(float)(-sin_long), (float)cos_long, 0.0f},
            {(float)(-cos_lat * cos_long), (float)(-cos_lat * sin_long), (float)(-sin_lat)}};
        float C_n_e[3][3];
        matrix.TRANSPOSE(3, 3, &C_e_n[0][0], &C_n_e[0][0]);

        float v_ned[3] = {v_n, v_e, v_d};
        matrix.MATRIX_VECTOR(3, 3, v_eb_e, &C_n_e[0][0], v_ned);
    }

    void ECEF2NED(double &L_b, double &lambda_b, double &h_b,
                  float v_eb_n[3], float C_b_n[3][3],
                  const double r_eb_e[3], const float v_eb_e[3], const float C_b_e[3][3])
    {
        // Convert position using Borkowski closed‑form exact solution
        // From (2.113)
        lambda_b = atan2(r_eb_e[1], r_eb_e[0]);

        // From (C.29) and (C.30)
        double k1 = sqrt(1.0 - e * e) * fabs(r_eb_e[2]);
        double k2 = e * e * R_0;
        double beta = sqrt(r_eb_e[0] * r_eb_e[0] + r_eb_e[1] * r_eb_e[1]);
        double E = (k1 - k2) / beta;
        double F = (k1 + k2) / beta;

        // From (C.31)
        double P = (4.0 / 3.0) * (E * F + 1.0);

        // From (C.32)
        double Q = 2.0 * (E * E - F * F);

        // From (C.33)
        double D = P * P * P + Q * Q;

        // From (C.34)
        double V = pow(sqrt(D) - Q, 1.0 / 3.0) - pow(sqrt(D) + Q, 1.0 / 3.0);

        // From (C.35)
        double G = 0.5 * (sqrt(E * E + V) + E);

        // From (C.36)
        double T = sqrt(G * G + (F - V * G) / (2.0 * G - E)) - G;

        int sign_r = (r_eb_e[2] > 0) ? 1 : (r_eb_e[2] < 0 ? -1 : 0);

        // From (C.37)
        L_b = sign_r * atan((1.0 - T * T) / (2.0 * T * sqrt(1.0 - e * e)));

        // From (C.38)
        h_b = (beta - R_0 * T) * cos(L_b) + (r_eb_e[2] - sign_r * R_0 * sqrt(1.0 - e * e)) * sin(L_b);

        // Calculate ECEF to NED coordinate transformation matrix using (2.150)
        double cos_lat = cos(L_b);
        double sin_lat = sin(L_b);
        double cos_long = cos(lambda_b);
        double sin_long = sin(lambda_b);

        float C_e_n[3][3] = {
            {(float)(-sin_lat * cos_long), (float)(-sin_lat * sin_long), (float)cos_lat},
            {(float)(-sin_long), (float)cos_long, 0.0f},
            {(float)(-cos_lat * cos_long), (float)(-cos_lat * sin_long), (float)(-sin_lat)}};

        // Transform velocity using (2.73) – velocity remains float
        matrix.MATRIX_VECTOR(3, 3, v_eb_n, &C_e_n[0][0], v_eb_e);

        // Transform attitude using (2.15)
        matrix.MATRIX_MULTIPLY(3, 3, 3, &C_e_n[0][0], &C_b_e[0][0], &C_b_n[0][0]);
    }
};

#endif // CONVERSIONS_H