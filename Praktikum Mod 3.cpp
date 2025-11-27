#include <iostream>
#include <cmath>
#include <vector>
#include <iomanip>
using namespace std;
double lagrangeVerbose(const vector<double>& x, const vector<double>& y, double xp) {
    cout << "\n=== PROSES INTERPOLASI LAGRANGE x = " << xp << " ===\n";
    double yp = 0.0;
    int n = x.size();

    for (int i = 0; i < n; i++) {
        double L = 1.0;
        cout << "\nL" << i << "(x): ";
        for (int j = 0; j < n; j++) {
            if (i != j) {
                double term = (xp - x[j]) / (x[i] - x[j]);
                cout << term << " ";
                L *= term;
            }
        }
        cout << "\nNilai L" << i << " = " << L;
        yp += L * y[i];
        cout << "\nKontribusi ke Y: L" << i << "*" << y[i] << " = " << L * y[i] << "\n";
    }

    return yp;
}
void linearRegression(const vector<double>& x, const vector<double>& y, double& a, double& b) {
    cout << "\n=== PROSES REGRESI LINEAR y = a + bx ===\n";

    int n = x.size();
    double sumx = 0, sumy = 0, sumxy = 0, sumx2 = 0;

    for (int i = 0; i < n; i++) {
        sumx += x[i];
        sumy += y[i];
        sumxy += x[i] * y[i];
        sumx2 += x[i] * x[i];
    }

    cout << "Sum x = " << sumx << endl;
    cout << "Sum y = " << sumy << endl;
    cout << "Sum xy = " << sumxy << endl;
    cout << "Sum x^2 = " << sumx2 << endl;

    b = (n * sumxy - sumx * sumy) / (n * sumx2 - sumx * sumx);
    a = (sumy - b * sumx) / n;

    cout << "Persamaan: y = " << a << " + " << b << "x\n";
}
void quadraticRegression(const vector<double>& x, const vector<double>& y,
                         double& a, double& b, double& c) {

    cout << "\n=== PROSES REGRESI KUADRATIK y = ax^2 + bx + c ===\n";

    int n = x.size();
    double Sx=0, Sx2=0, Sx3=0, Sx4=0;
    double Sy=0, Sxy=0, Sx2y=0;

    for (int i = 0; i < n; i++) {
        double xi = x[i], yi = y[i];
        double xi2 = xi * xi;
        Sx += xi;
        Sx2 += xi2;
        Sx3 += xi2 * xi;
        Sx4 += xi2 * xi2;
        Sy += yi;
        Sxy += xi * yi;
        Sx2y += xi2 * yi;
    }

    cout << "Sx = " << Sx << endl;
    cout << "Sx2 = " << Sx2 << endl;
    cout << "Sx3 = " << Sx3 << endl;
    cout << "Sx4 = " << Sx4 << endl;
    cout << "Sy = " << Sy << endl;
    cout << "Sxy = " << Sxy << endl;
    cout << "Sx2y = " << Sx2y << endl;

    double D = n*(Sx2*Sx4 - Sx3*Sx3)
             - Sx*(Sx*Sx4 - Sx2*Sx3)
             + Sx2*(Sx*Sx3 - Sx2*Sx2);

    double Da = Sy*(Sx2*Sx4 - Sx3*Sx3)
              - Sx*(Sxy*Sx4 - Sx3*Sx2y)
              + Sx2*(Sxy*Sx3 - Sx2*Sx2y);

    double Db = n*(Sxy*Sx4 - Sx3*Sx2y)
              - Sy*(Sx*Sx4 - Sx2*Sx3)
              + Sx2*(Sx*Sx2y - Sx2*Sxy);

    double Dc = n*(Sx2*Sx2y - Sxy*Sx3)
              - Sx*(Sx*Sx2y - Sxy*Sx2)
              + Sy*(Sx*Sx3 - Sx2*Sx2);

    cout << "Determinan D = " << D << endl;
    cout << "Da = " << Da << endl;
    cout << "Db = " << Db << endl;
    cout << "Dc = " << Dc << endl;

    a = Da / D;
    b = Db / D;
    c = Dc / D;

    cout << "Persamaan: y = " << a << "x^2 + " << b << "x + " << c << endl;
}
void exponentialRegression(const vector<double>& x, const vector<double>& y, double& a, double& b) {
    cout << "\n=== PROSES REGRESI EKSPONENSIAL y = a e^(bx) ===\n";

    int n = x.size();
    double sumx=0, sumlny=0, sumxlny=0, sumx2=0;

    for (int i = 0; i < n; i++) {
        sumx += x[i];
        sumlny += log(y[i]);
        sumxlny += x[i] * log(y[i]);
        sumx2 += x[i] * x[i];
    }

    cout << "Sum x = " << sumx << endl;
    cout << "Sum ln y = " << sumlny << endl;
    cout << "Sum x ln y = " << sumxlny << endl;
    cout << "Sum x^2 = " << sumx2 << endl;

    b = (n * sumxlny - sumx * sumlny) / (n * sumx2 - sumx * sumx);

    double ln_a = (sumlny - b * sumx) / n;
    a = exp(ln_a);

    cout << "Persamaan: y = " << a << " * e^(" << b << "x)\n";
}


int main() {
    vector<double> x = {1,2,3,4,5,6,7,8};
    vector<double> y = {1.557,1.213,0.944,0.735,0.573,0.446,0.3476,0.2706};

    double a, b, c;
    
    cout << fixed << setprecision(6);
    linearRegression(x, y, a, b);
    quadraticRegression(x, y, a, b, c);
    exponentialRegression(x, y, a, b);
    vector<double> x_half(x.begin(), x.begin() + 4);
    vector<double> y_half(y.begin(), y.begin() + 4);
    double L_half = lagrangeVerbose(x_half, y_half, 5.5);
    cout << "\nHasil akhir Lagrange (setengah data): " << L_half << endl;
    double L_full = lagrangeVerbose(x, y, 5.5);
    cout << "\nHasil akhir Lagrange (semua data): " << L_full << endl;

    return 0;
}
