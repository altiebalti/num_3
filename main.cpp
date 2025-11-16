// Зроблено Тимченко Олександром ТК-31
// Варіант 6
//  |-              -|
//  | 4.1  0.4  1.3  |
//  | 0.4  2.2  1.7  |
//  | 1.3  1.7  0.5  |
//  |-              -|

#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>

#define EPSILON 1e-9
#define printPrecision 4

using namespace std;

using Matrix = vector<vector<double>>;

void printMatrix(const Matrix& matrix) {
    for (const auto& row : matrix) {
        for (double val : row) {
            cout << fixed << setprecision(printPrecision) << setw(10) << val;
        }
        cout << endl;
    }
}

void findMaxOffDiagonal(const Matrix& A, int& p, int& q) {
    double maxVal = 0.0;
    int n = A.size();
    p = -1;
    q = -1;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (abs(A[i][j]) > maxVal) {
                maxVal = abs(A[i][j]);
                p = i;
                q = j;
            }
        }
    }
}

void jacobiRotation(Matrix& A, Matrix& V, double tol = EPSILON) {
    int n = A.size();
    V = Matrix(n, vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        V[i][i] = 1.0;
    }

    int p, q;
    int iterations = 0;

    while (true) {
        findMaxOffDiagonal(A, p, q);

        if (p == -1 || abs(A[p][q]) < tol) {
            break;
        }

        double app = A[p][p];
        double aqq = A[q][q];
        double apq = A[p][q];

        double theta;
        if (abs(app - aqq) < 1e-12) {
            theta = (app > aqq) ? M_PI / 4.0 : -M_PI / 4.0;
        } else {
            theta = 0.5 * atan(2.0 * apq / (app - aqq));
        }

        double c = cos(theta);
        double s = sin(theta);

        Matrix A_old = A;
        
        A[p][p] = c * c * A_old[p][p] + 2 * c * s * A_old[p][q] + s * s * A_old[q][q];
        A[q][q] = s * s * A_old[p][p] - 2 * c * s * A_old[p][q] + c * c * A_old[q][q];
        A[p][q] = 0.0;
        A[q][p] = 0.0;

        for (int i = 0; i < n; ++i) {
            if (i != p && i != q) {
                double aip = A_old[i][p];
                double aiq = A_old[i][q];
                A[i][p] = c * aip + s * aiq;
                A[p][i] = A[i][p];
                A[i][q] = -s * aip + c * aiq;
                A[q][i] = A[i][q];
            }
        }
        
        Matrix V_old = V;
        for (int i = 0; i < n; i++) {
            double vip = V_old[i][p];
            double viq = V_old[i][q];
            V[i][p] = c * vip + s * viq;
            V[i][q] = -s * vip + c * viq;
        }

        iterations++;
        cout << "\nІтерація " << iterations << ":" << endl;
        cout << "Поворот для елемента (" << p << ", " << q << ") = " << apq << endl;
        cout << "Матриця A:" << endl;
        printMatrix(A);
    }

    cout << "\nЗагальна кількість ітерацій: " << iterations << endl;
}

int main() {
    Matrix A = {
        {4.1, 0.4, 1.3},
        {0.4, 2.2, 1.7},
        {1.3, 1.7, 0.5}
    };

    cout << "Початкова матриця A:" << endl;
    printMatrix(A);

    Matrix V;

    jacobiRotation(A, V);

    cout << "\nВлсані значення:" << endl;
    for (int i = 0; i < A.size(); ++i) {
        cout << "  " << fixed << setprecision(printPrecision) << A[i][i] << endl;
    }

    cout << "\nВласні вектори:" << endl;
    printMatrix(V);

    return 0;
}



