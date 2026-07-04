/* Manuel Pedraza Durán */
/* En este codigo se implementa la descomposición de una matriz en factores L y U en la versión de Crout */
/*Con ello podremos resolver sistemas de ecuaciones lineales de manera eficiente*/
/* Librerías */
#include <stdio.h>
#include <stdlib.h>

/* Definimos una variable para el tamaño de la matriz y funcione para diferentes tamaños */
#define N 4

/* Imprime una matriz N×N, en este caso la matriz A */
void Imprimir_matriz(const char *Matriz_A, double M[N][N]) {
    printf("%s:\n", Matriz_A);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++)
            printf("%10.5f ", M[i][j]);
        printf("\n");
    }
    printf("\n");
}

/* Imprime un vector de tamaño N, en este caso el vector b */
void Imprimir_vector(const char *Vector_b, double v[N]) {
    printf("%s:\n", Vector_b);
    for (int i = 0; i < N; i++)
        printf("  [%d] = %10.5f\n", i, v[i]);
    printf("\n");
}

/* Descomposición de LU en versión Crout */
/* - La diagonal y triángulo superior de A contienen U.
   - El triángulo inferior (sin diagonal) contiene los multiplicadores de L.
   - La diagonal de L siempre es 1.
   - Guardamos los pivotes reales en pivots[] */
void Descomposicion_LU_Crout(double A[N][N], double pivots[N]) {
    for (int k = 0; k < N; k++) {

        // Guarda el pivote antes de normalizar //
        pivots[k] = A[k][k];

        // Normaliza fila k. La diagonal de U queda en 1 //
        double pivot = A[k][k];
        for (int j = k; j < N; j++)
            A[k][j] /= pivot;

        // Elimina hacia abajo. Los multiplicadores quedan sin normalizar en la diagonal de L //
        for (int i = k + 1; i < N; i++) {
            double factor = A[i][k];            // guardar factor antes de eliminar //
            for (int j = k; j < N; j++)
                A[i][j] -= factor * A[k][j];
            A[i][k] = factor;                   // restaurar factor en su posición //
        }
    }
}

/* Sustitución hacia adelante: */
/* - Resuelve Ly = b
   - L tiene pivotes reales en la diagonal */
void Sustitucion_hacia_adelante(double A[N][N], double pivots[N], double b[N], double y[N]) {
    for (int i = 0; i < N; i++) {
        y[i] = b[i];
        for (int j = 0; j < i; j++)
            y[i] -= A[i][j] * y[j];
        y[i] /= pivots[i];
    }
}

/* Sustitución hacia atrás:
/* - Resuelve Ux = y
   - U tiene unos en la diagonal */
void Sustitucion_hacia_atras(double A[N][N], double y[N], double x[N]) {
    for (int i = N - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < N; j++)
            x[i] -= A[i][j] * x[j];
    }
}

/* Extrae L y U desde A factorizada */
void Extraer_LU(double A[N][N], double pivots[N],
                double L[N][N], double U[N][N]) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (i > j) {
                L[i][j] = A[i][j];    // triángulo inferior de L     //
                U[i][j] = 0.0;
            } else if (i == j) {
                L[i][j] = pivots[i];  // diagonal de L = pivote real //
                U[i][j] = 1.0;        // diagonal de U = 1           //
            } else {
                L[i][j] = 0.0;
                U[i][j] = A[i][j];    // triángulo superior de U     //
            }
        }
    }
}

/* Ingresamos nuestros datos */
int main(void) {

    // Matriz A, se define como un arreglo bidimensional de tamaño N×N, en este caso N=4 //
    double A[N][N] = {
        { 3, -1,  4, -1},
        {-1, -1,  3,  1},
        { 2,  3, -1, -1},
        { 7,  1,  1,  2}
    };

    // Vector b, se define como un arreglo unidimensional de tamaño N, en este caso N=4 //
    double b[N] = {10, 5, 1, -20};

    // Guardamos copia de A original antes de factorizar //
    double A_orig[N][N];
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            A_orig[i][j] = A[i][j];

    // Mostrar datos de entrada //
    Imprimir_matriz("A (original)", A_orig);
    Imprimir_vector("b", b);

    // Factorizar //
    double pivots[N];
    Descomposicion_LU_Crout(A, pivots);

    // Extraer y mostrar L y U //
    double L[N][N] = {0}, U[N][N] = {0};
    Extraer_LU(A, pivots, L, U);

    Imprimir_matriz("L", L);
    Imprimir_matriz("U", U);

    // Resolver sistema Ax = b //
    double y[N], x[N];
    Sustitucion_hacia_adelante(A, pivots, b, y);
    Sustitucion_hacia_atras(A, y, x);

    // Mostrar resultados //
    Imprimir_vector("y (solución intermedia Ly = b)", y);
    Imprimir_vector("x (solución final Ux = y)", x);

    return 0;
}