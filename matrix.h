#ifndef MATRIX_H
#define MATRIX_H

#include <cmath>
#include <cstring>  // for memcpy (used in invert6x6)

class MATRIX
{
public:
    // ---------- Float versions ----------
    static void MATRIX_VECTOR(int rows, int cols,
                              float *c,          // result (rows x 1)
                              const float *b,    // matrix (rows x cols)
                              const float *a)    // vector (cols x 1)
    {
        for (int i = 0; i < rows; i++)
        {
            c[i] = 0.0f;
            for (int j = 0; j < cols; j++)
                c[i] += b[i * cols + j] * a[j];
        }
    }

    static void TRANSPOSE(int rows, int cols,
                          const float *A,
                          float *AT)
    {
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++)
                AT[j * rows + i] = A[i * cols + j];
    }

    static void MATRIX_MULTIPLY(int rowsA, int colsA, int colsB,
                                const float *A,
                                const float *B,
                                float *C)
    {
        for (int i = 0; i < rowsA; i++)
        {
            for (int j = 0; j < colsB; j++)
            {
                C[i * colsB + j] = 0.0f;
                for (int k = 0; k < colsA; k++)
                    C[i * colsB + j] += A[i * colsA + k] * B[k * colsB + j];
            }
        }
    }

    // ---------- Double versions ----------
    static void MATRIX_VECTOR(int rows, int cols,
                              double *c,
                              const double *b,
                              const double *a)
    {
        for (int i = 0; i < rows; i++)
        {
            c[i] = 0.0;
            for (int j = 0; j < cols; j++)
                c[i] += b[i * cols + j] * a[j];
        }
    }

    static void TRANSPOSE(int rows, int cols,
                          const double *A,
                          double *AT)
    {
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++)
                AT[j * rows + i] = A[i * cols + j];
    }

    static void MATRIX_MULTIPLY(int rowsA, int colsA, int colsB,
                                const double *A,
                                const double *B,
                                double *C)
    {
        for (int i = 0; i < rowsA; i++)
        {
            for (int j = 0; j < colsB; j++)
            {
                C[i * colsB + j] = 0.0;
                for (int k = 0; k < colsA; k++)
                    C[i * colsB + j] += A[i * colsA + k] * B[k * colsB + j];
            }
        }
    }

    // ---------- Utility functions (float) ----------
    static void skewSymmetric(const float v[3], float out[3][3])
    {
        out[0][0] = 0.0f;    out[0][1] = -v[2];   out[0][2] =  v[1];
        out[1][0] =  v[2];   out[1][1] = 0.0f;    out[1][2] = -v[0];
        out[2][0] = -v[1];   out[2][1] =  v[0];   out[2][2] = 0.0f;
    }

    static void cross3(const float a[3], const float b[3], float out[3])
    {
        out[0] = a[1] * b[2] - a[2] * b[1];
        out[1] = a[2] * b[0] - a[0] * b[2];
        out[2] = a[0] * b[1] - a[1] * b[0];
    }

    // ---------- Utility functions (double) ----------
    static void skewSymmetric(const double v[3], double out[3][3])
    {
        out[0][0] = 0.0;    out[0][1] = -v[2];   out[0][2] =  v[1];
        out[1][0] =  v[2];  out[1][1] = 0.0;     out[1][2] = -v[0];
        out[2][0] = -v[1];  out[2][1] =  v[0];   out[2][2] = 0.0;
    }

    static void cross3(const double a[3], const double b[3], double out[3])
    {
        out[0] = a[1] * b[2] - a[2] * b[1];
        out[1] = a[2] * b[0] - a[0] * b[2];
        out[2] = a[0] * b[1] - a[1] * b[0];
    }

    // ---------- Specialised 6x6 inversion (double) ----------
    static bool invert6x6(const double in[6][6], double out[6][6])
    {
        double tmp[6][12];
        // Augment with identity
        for (int i = 0; i < 6; i++)
        {
            for (int j = 0; j < 6; j++)
            {
                tmp[i][j] = in[i][j];
                tmp[i][j + 6] = (i == j) ? 1.0 : 0.0;
            }
        }

        // Gauss-Jordan elimination
        for (int col = 0; col < 6; col++)
        {
            // Find pivot
            int pivot = col;
            double max_val = fabs(tmp[col][col]);
            for (int row = col + 1; row < 6; row++)
            {
                if (fabs(tmp[row][col]) > max_val)
                {
                    max_val = fabs(tmp[row][col]);
                    pivot = row;
                }
            }
            if (max_val < 1e-12)
                return false; // singular

            // Swap rows
            if (pivot != col)
            {
                for (int k = 0; k < 12; k++)
                {
                    double t = tmp[col][k];
                    tmp[col][k] = tmp[pivot][k];
                    tmp[pivot][k] = t;
                }
            }

            // Normalize pivot row
            double piv_val = tmp[col][col];
            for (int k = 0; k < 12; k++)
                tmp[col][k] /= piv_val;

            // Eliminate other rows
            for (int row = 0; row < 6; row++)
            {
                if (row == col) continue;
                double factor = tmp[row][col];
                for (int k = 0; k < 12; k++)
                    tmp[row][k] -= factor * tmp[col][k];
            }
        }

        // Extract inverse from right half
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++)
                out[i][j] = tmp[i][j + 6];
        return true;
    }
};

#endif // MATRIX_H