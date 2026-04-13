/*
 * ╔══════════════════════════════════════════════════════════════╗
 *   NUMERICAL METHODS - Machine Problem
 *   2nd Year Computer Engineering
 *
 *   TOPIC SET 3  →  Newton's Method
 *                   Gauss-Seidel
 *                   Lagrange Interpolation
 *
 *   TOPIC SET 7  →  Simpson's 3/8 Rule
 *
 *   TOPIC SET 8  →  Richardson Extrapolation
 * ╚══════════════════════════════════════════════════════════════╝
 */

#include <iostream>
#include <cmath>
#include <iomanip>
#include <string>
#include <windows.h>
using namespace std;

// ============================================================
//   DISPLAY
// ============================================================

void printLine()       { cout << string(60, '-') << "\n"; }
void printDoubleLine() { cout << string(60, '=') << "\n"; }

void printHeader(const string& title) {
    cout << "\n";
    printDoubleLine();
    cout << " " << string((58 - (int)title.length()) / 2, ' ') << title << "\n";
    printDoubleLine();
}

void printSubHeader(const string& title) {
    cout << "\n"; printLine();
    cout << "  " << title << "\n";
    printLine();
}

// ============================================================
//   SHARED INPUT HELPERS
// ============================================================

int calculatePrecision(double tol) {
    return (tol <= 0) ? 6 : abs((int)log10(tol));
}

// Prompt for tolerance + max iterations, return precision
int inputToleranceAndIter(double& tol, int& maxIter, const string& tolLabel = "tolerance") {
    cout << "  Enter " << tolLabel << " (e.g. 0.0001): "; cin >> tol;
    cout << "  Enter max iterations (e.g. 100): ";        cin >> maxIter;
    return calculatePrecision(tol);
}

int inputPrecision() {
    int p; cout << "  Enter desired decimal places for output (e.g. 4): "; cin >> p; return p;
}

// ============================================================
//   FUNCTION TYPE ENUM & STRUCTS
// ============================================================

enum FuncType {
    FUNC_POLYNOMIAL = 1, FUNC_TRIG_SIN, FUNC_TRIG_COS,
    FUNC_TRIG_TAN, FUNC_EXP, FUNC_LOG, FUNC_COMBINED
};

struct TransFunc {
    double sinA, sinB, cosC, cosD, tanE, tanF;
    double expG, expH, logI, logJ;
    double polyCoeffs[20];
    int    polyDegree;
    bool   hasPolynomial;
};

struct FuncData {
    FuncType type;
    double A, B;
    double coeffs[20];
    int    degree;
    TransFunc tf;
};

// ============================================================
//   POLYNOMIAL HELPERS
// ============================================================

double evalPoly(double c[], int deg, double x) {
    double r = c[0];
    for (int i = 1; i <= deg; i++) r = r * x + c[i];
    return r;
}

double evalPolyDerivative(double c[], int deg, double x) {
    if (deg == 0) return 0.0;
    double r = deg * c[0];
    for (int i = 1; i < deg; i++) r = r * x + (double)(deg - i) * c[i];
    return r;
}

void printPolyString(double c[], int deg) {
    cout << "  f(x) = ";
    bool first = true;
    for (int i = 0; i <= deg; i++) {
        int pw = deg - i; double v = c[i];
        if (v == 0.0) continue;
        if (!first) { cout << (v < 0 ? " - " : " + "); v = fabs(v); }
        if      (pw == 0) cout << v;
        else if (pw == 1) { if (v != 1.0) cout << v; cout << "x"; }
        else              { if (v != 1.0) cout << v; cout << "x^" << pw; }
        first = false;
    }
    if (first) cout << "0";
    cout << "\n";
}

int inputPolynomial(double c[], int maxDeg) {
    int deg;
    cout << "\n  How many coefficients? (degree + 1, e.g. 4 for a cubic): ";
    cin >> deg; deg--;
    if (deg < 0 || deg > maxDeg) { cout << "  Invalid. Using degree 2.\n"; deg = 2; }
    cout << "  Enter " << (deg + 1) << " coefficients, highest power first.\n";
    cout << "  Example for x^3 - x - 2: enter  1  0  -1  -2\n  Coefficients: ";
    for (int i = 0; i <= deg; i++) cin >> c[i];
    cout << "\n  Polynomial entered: "; printPolyString(c, deg);
    return deg;
}

// ============================================================
//   FUNCTION EVALUATORS
// ============================================================

double evalFunc(const FuncData& f, double x) {
    switch (f.type) {
        case FUNC_POLYNOMIAL: return evalPoly(const_cast<double*>(f.coeffs), f.degree, x);
        case FUNC_TRIG_SIN:   return f.A * sin(f.B * x);
        case FUNC_TRIG_COS:   return f.A * cos(f.B * x);
        case FUNC_TRIG_TAN:   return f.A * tan(f.B * x);
        case FUNC_EXP:        return f.A * exp(f.B * x);
        case FUNC_LOG: {
            double arg = f.B * x;
            return (arg <= 0) ? 1e300 : f.A * log(arg);
        }
        case FUNC_COMBINED: {
            const TransFunc& t = f.tf;
            double v = t.sinA * sin(t.sinB * x) + t.cosC * cos(t.cosD * x)
                     + t.tanE * tan(t.tanF * x) + t.expG * exp(t.expH * x);
            if (t.logJ * x > 0) v += t.logI * log(t.logJ * x);
            if (t.hasPolynomial)
                v += evalPoly(const_cast<double*>(t.polyCoeffs), t.polyDegree, x);
            return v;
        }
    }
    return 0.0;
}

double evalFuncDerivative(const FuncData& f, double x) {
    switch (f.type) {
        case FUNC_POLYNOMIAL: return evalPolyDerivative(const_cast<double*>(f.coeffs), f.degree, x);
        case FUNC_TRIG_SIN:   return  f.A * f.B * cos(f.B * x);
        case FUNC_TRIG_COS:   return -f.A * f.B * sin(f.B * x);
        case FUNC_TRIG_TAN: {
            double c = cos(f.B * x);
            return (fabs(c) < 1e-12) ? 1e300 : f.A * f.B / (c * c);
        }
        case FUNC_EXP:  return f.A * f.B * exp(f.B * x);
        case FUNC_LOG: {
            double arg = f.B * x;
            return (arg <= 0) ? 1e300 : f.A / x;
        }
        case FUNC_COMBINED: {
            double h = 1e-6;
            return (evalFunc(f, x + h) - evalFunc(f, x - h)) / (2.0 * h);
        }
    }
    return 0.0;
}

// ============================================================
//   FUNCTION INPUT
// ============================================================

void printFuncTypeMenu() {
    cout << "\n  Select function type:\n"
         << "  1. Polynomial        (e.g. x^3 - x - 2)\n"
         << "  2. sin(x) based      (A*sin(B*x))\n"
         << "  3. cos(x) based      (A*cos(B*x))\n"
         << "  4. tan(x) based      (A*tan(B*x))\n"
         << "  5. Exponential       (A*e^(B*x))\n"
         << "  6. Natural Log       (A*ln(B*x))\n"
         << "  7. Combined          (mix of trig + exp + log + poly)\n";
    printLine();
    cout << "  Choice: ";
}

// For simple A*func(B*x) types: prompt and echo
void inputAB(FuncData& f, const string& name, const string& note = "") {
    cout << "  Enter A: "; cin >> f.A;
    cout << "  Enter B: "; cin >> f.B;
    cout << "\n  f(x) = " << f.A << " * " << name << "(" << f.B << " * x)\n";
    if (!note.empty()) cout << "  Note: " << note << "\n";
}

void printFuncDescription(const FuncData& f) {
    cout << "  f(x) = ";
    switch (f.type) {
        case FUNC_POLYNOMIAL:
            printPolyString(const_cast<double*>(f.coeffs), f.degree); return;
        case FUNC_TRIG_SIN: cout << f.A << " * sin(" << f.B << " * x)\n"; break;
        case FUNC_TRIG_COS: cout << f.A << " * cos(" << f.B << " * x)\n"; break;
        case FUNC_TRIG_TAN: cout << f.A << " * tan(" << f.B << " * x)\n"; break;
        case FUNC_EXP:      cout << f.A << " * e^("  << f.B << " * x)\n"; break;
        case FUNC_LOG:      cout << f.A << " * ln("  << f.B << " * x)\n"; break;
        case FUNC_COMBINED: {
            const TransFunc& t = f.tf;
            cout << t.sinA << "*sin(" << t.sinB << "x) + "
                 << t.cosC << "*cos(" << t.cosD << "x) + "
                 << t.tanE << "*tan(" << t.tanF << "x) + "
                 << t.expG << "*e^("  << t.expH << "x) + "
                 << t.logI << "*ln("  << t.logJ << "x)";
            if (t.hasPolynomial) cout << " + [polynomial]";
            cout << "\n"; break;
        }
    }
}

FuncData inputFunction() {
    FuncData f;
    printFuncTypeMenu();
    int choice; cin >> choice;
    if (choice < 1 || choice > 7) { cout << "  Invalid. Defaulting to polynomial.\n"; choice = 1; }
    f.type = (FuncType)choice;

    switch (f.type) {
        case FUNC_POLYNOMIAL: f.degree = inputPolynomial(f.coeffs, 18); break;
        case FUNC_TRIG_SIN:   cout << "  Function: A * sin(B * x)\n"; inputAB(f, "sin", "angles in RADIANS"); break;
        case FUNC_TRIG_COS:   cout << "  Function: A * cos(B * x)\n"; inputAB(f, "cos", "angles in RADIANS"); break;
        case FUNC_TRIG_TAN:   cout << "  Function: A * tan(B * x)\n"; inputAB(f, "tan", "angles in RADIANS. Avoid x near pi/2 asymptotes."); break;
        case FUNC_EXP:        cout << "  Function: A * e^(B * x)\n";  inputAB(f, "e^"); break;
        case FUNC_LOG:        cout << "  Function: A * ln(B * x)\n";  inputAB(f, "ln", "B*x must be > 0. Domain restricted."); break;
        case FUNC_COMBINED: {
            cout << "\n  Combined: A*sin(Bx) + C*cos(Dx) + E*tan(Fx) + G*e^(Hx) + I*ln(Jx) + [optional poly]\n"
                 << "  (Enter 0 for any coefficient to omit that term)\n\n";
            // Structured term input
            struct { const char* label; double *a, *b; } terms[] = {
                {"sin", &f.tf.sinA, &f.tf.sinB},
                {"cos", &f.tf.cosC, &f.tf.cosD},
                {"tan", &f.tf.tanE, &f.tf.tanF},
                {"exp", &f.tf.expG, &f.tf.expH},
                {"log", &f.tf.logI, &f.tf.logJ},
            };
            const char* labels[] = {"A","C","E","G","I"};
            const char* blabs[]  = {"B","D","F","H","J"};
            for (int i = 0; i < 5; i++) {
                cout << "  " << terms[i].label << " term  -  " << labels[i] << ": "; cin >> *terms[i].a;
                cout << "               "                       << blabs[i]  << ": "; cin >> *terms[i].b;
            }
            cout << "\n  Add a polynomial term? (1=yes, 0=no): ";
            int addPoly; cin >> addPoly;
            f.tf.hasPolynomial = (addPoly == 1);
            if (f.tf.hasPolynomial) f.tf.polyDegree = inputPolynomial(f.tf.polyCoeffs, 18);
            else                    f.tf.polyDegree = 0;
            break;
        }
    }
    return f;
}

// ============================================================
//   TOPIC SET 3 - METHOD 1: NEWTON'S METHOD
// ============================================================

void newtonsMethod() {
    printHeader("NEWTON'S METHOD  (Root Finding)");
    FuncData f = inputFunction();

    double x, tol; int maxIter;
    cout << "\n  Enter initial guess x0: "; cin >> x;
    int prec = inputToleranceAndIter(tol, maxIter, "Absolute Error");

    printSubHeader("Iteration Table");
    cout << setw(12) << "Iteration" << setw(16) << "x"
         << setw(16) << "f(x)" << setw(16) << "Absolute Error" << "\n";
    printLine();

    for (int i = 1; i <= maxIter; i++) {
        double fx = evalFunc(f, x), fpx = evalFuncDerivative(f, x);
        if (fabs(fpx) < 1e-12) { cout << "  Derivative too close to zero. Stopping.\n"; return; }

        double x_new = x - fx / fpx, err = fabs(x_new - x);
        cout << setw(12) << i
             << setw(16) << fixed << setprecision(prec) << x_new
             << setw(16) << evalFunc(f, x_new)
             << setw(16) << err << "\n";
        x = x_new;

        if (err < tol) {
            printSubHeader("Result");
            cout << "  Root found after " << i << " iterations.\n"
                 << "  x       ≈ " << fixed << setprecision(prec) << x << "\n"
                 << "  f(x)    = " << evalFunc(f, x) << "\n";
            printLine(); return;
        }
    }
    cout << "\n  Did not converge within " << maxIter << " iterations.\n"
         << "  Best estimate: x ≈ " << fixed << setprecision(prec) << x << "\n";
}

// ============================================================
//   TOPIC SET 3 - METHOD 2: GAUSS-SEIDEL
// ============================================================

void gaussSeidel() {
    printHeader("GAUSS-SEIDEL  (Linear Systems)");

    int n;
    cout << "\n  Enter number of equations (max 10): "; cin >> n;
    if (n < 1 || n > 10) { cout << "  Invalid size.\n"; return; }

    double a[10][10], b[10], x[10] = {};
    cout << "\n  Enter the augmented matrix, one row at a time.\n"
         << "  Each row: " << n << " coefficients, then the b value.\n\n";
    for (int i = 0; i < n; i++) {
        cout << "  Row " << (i + 1) << ": ";
        for (int j = 0; j < n; j++) cin >> a[i][j];
        cin >> b[i];
    }

    double tol; int maxIter;
    int prec = inputToleranceAndIter(tol, maxIter);

    printSubHeader("Iteration Table");
    cout << setw(10) << "Iter";
    for (int i = 0; i < n; i++) cout << setw(14) << ("x" + to_string(i + 1));
    cout << setw(16) << "Abs Error" << "\n";
    printLine();

    for (int iter = 1; iter <= maxIter; iter++) {
        double maxChange = 0.0;

        for (int i = 0; i < n; i++) {
            if (fabs(a[i][i]) < 1e-12) {
                cout << "  Zero on diagonal at row " << (i + 1) << ". Please reorder.\n"; return;
            }
            double sum = b[i];
            for (int j = 0; j < n; j++) if (j != i) sum -= a[i][j] * x[j];
            double x_new = sum / a[i][i], change = fabs(x_new - x[i]);
            if (change > maxChange) maxChange = change;
            x[i] = x_new;
        }

        cout << setw(10) << iter;
        for (int i = 0; i < n; i++) cout << setw(14) << fixed << setprecision(prec) << x[i];
        cout << setw(16) << maxChange << "\n";

        if (maxChange < tol) {
            printSubHeader("Result");
            cout << "  Converged after " << iter << " iterations.\n\n";
            for (int i = 0; i < n; i++)
                cout << "  x" << (i+1) << " = " << fixed << setprecision(prec) << x[i] << "\n";
            printLine(); return;
        }
    }
    cout << "\n  Max iterations reached. Best estimate:\n";
    for (int i = 0; i < n; i++)
        cout << "  x" << (i+1) << " = " << fixed << setprecision(prec) << x[i] << "\n";
}

// ============================================================
//   TOPIC SET 3 - METHOD 3: LAGRANGE INTERPOLATION
// ============================================================

void lagrangeInterpolation() {
    printHeader("LAGRANGE INTERPOLATION");

    int n; cout << "\n  Enter number of data points: "; cin >> n;
    double xp[50], yp[50];
    cout << "  Enter each point as:  x  y\n\n";
    for (int i = 0; i < n; i++) { cout << "  Point " << (i+1) << ": "; cin >> xp[i] >> yp[i]; }

    double xi; cout << "\n  Enter the x value to interpolate at: "; cin >> xi;
    int prec = inputPrecision();

    double result = 0.0;
    printSubHeader("Iteration Table");
    cout << setw(6) << "i" << setw(14) << "y_i"
         << setw(16) << "L_i(x)" << setw(18) << "y_i * L_i(x)" << "\n";
    printLine();

    for (int i = 0; i < n; i++) {
        double L = 1.0;
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            double denom = xp[i] - xp[j];
            if (fabs(denom) < 1e-12) { cout << "  Error: two points share the same x value.\n"; return; }
            L *= (xi - xp[j]) / denom;
        }
        double term = yp[i] * L;
        result += term;
        cout << setw(6) << i
             << setw(14) << fixed << setprecision(prec) << yp[i]
             << setw(16) << setprecision(prec + 2) << L
             << setw(18) << term << "\n";
    }

    printSubHeader("Result");
    cout << "  Interpolated value at x = " << xi << ":\n"
         << "  P(" << xi << ") ≈ " << fixed << setprecision(prec) << result << "\n";
    printLine();
}

// ============================================================
//   TOPIC SET 7: SIMPSON'S 3/8 RULE
// ============================================================

void simpsons38Rule() {
    printHeader("SIMPSON'S 3/8 RULE  (Numerical Integration)");
    FuncData f = inputFunction();

    double a, b; int n;
    cout << "\n  Enter lower limit (a): "; cin >> a;
    cout << "  Enter upper limit (b): "; cin >> b;
    if (f.type == FUNC_LOG && f.B * a <= 0)
        cout << "  Warning: lower limit may be outside log domain (B*a must be > 0).\n";

    while (true) {
        cout << "  Enter number of intervals n (multiple of 3, max 12): "; cin >> n;
        if      (n <= 0)     cout << "  Error: n must be positive.\n";
        else if (n > 12)     cout << "  Error: n cannot exceed 12.\n";
        else if (n % 3 != 0) cout << "  Error: n must be a multiple of 3.\n";
        else break;
    }

    int prec = inputPrecision();
    double h = (b - a) / n;

    printSubHeader("Setup");
    cout << "  Function: "; printFuncDescription(f);
    cout << "  a = " << a << ",  b = " << b << ",  n = " << n << "\n"
         << "  h = (b - a) / n = (" << b << " - " << a << ") / "
         << n << " = " << fixed << setprecision(prec) << h << "\n";

    printSubHeader("Function Values & Coefficients");
    cout << setw(6)  << "i"     << setw(14) << "x[i]"
         << setw(18) << "f(x[i])" << setw(14) << "Coeff"
         << setw(18) << "Coeff * f(x[i])" << "\n";
    printLine();

    double sum = 0.0;
    for (int i = 0; i <= n; i++) {
        double xi = a + i * h, yi = evalFunc(f, xi);
        int coeff = (i == 0 || i == n) ? 1 : (i % 3 == 0) ? 2 : 3;
        sum += coeff * yi;
        cout << setw(6)  << i
             << setw(14) << fixed << setprecision(prec) << xi
             << setw(18) << yi << setw(14) << coeff
             << setw(18) << (coeff * yi) << "\n";
    }

    double integral = (3.0 * h / 8.0) * sum;
    printSubHeader("Result");
    cout << "  Weighted sum            = " << fixed << setprecision(prec + 2) << sum << "\n"
         << "  Multiplier  (3h/8)      = " << (3.0 * h / 8.0) << "\n"
         << "\n  Approximate integral ≈  " << fixed << setprecision(prec) << integral << "\n";
    printLine();
}

// ============================================================
//   TOPIC SET 8: BDD + RICHARDSON EXTRAPOLATION
// ============================================================

void numericalDifferentiation() {
    printHeader("NUMERICAL DIFFERENTIATION  (BDD + Richardson)");
    FuncData f = inputFunction();

    double x; int prec;
    cout << "\n  Enter the point x to differentiate at: "; cin >> x;

    int numSteps;
    cout << "  How many step sizes do you want to enter? "; cin >> numSteps;
    if (numSteps < 1 || numSteps > 10) { cout << "  Invalid. Must be between 1 and 10.\n"; return; }
    double hArr[10];
    for (int k = 0; k < numSteps; k++) {
        cout << "  Enter step size h[" << (k+1) << "]: "; cin >> hArr[k];
        if (hArr[k] <= 0) { cout << "  Step size must be positive.\n"; return; }
    }
    prec = inputPrecision();

    double exactDeriv = evalFuncDerivative(f, x);

    double D1[10] = {}; 

    for (int k = 0; k < numSteps; k++) {
        double h       = hArr[k];
        double f_xi    = evalFunc(f, x);
        double xi_m1   = x - h;
        double f_xi_m1 = evalFunc(f, xi_m1);
        double xi_m2   = x - 2.0 * h;
        double f_xi_m2 = evalFunc(f, xi_m2);
        double bddTrunc = (f_xi - f_xi_m1) / h;
        double bddAcc   = (3.0 * f_xi - 4.0 * f_xi_m1 + f_xi_m2) / (2.0 * h);
        D1[k] = bddTrunc;

        cout << "\n"
             << "  h        = " << fixed << setprecision(prec) << h    << "\n"
             << "  xi       = " << x                                    << "\n"
             << "\n"
             << "  f(xi)    = " << f_xi                                 << "\n"
             << "  xi-1     = " << xi_m1                                << "\n"
             << "  f(xi-1)  = " << f_xi_m1                              << "\n"
             << "  f'(xi)   = " << bddTrunc << " (truncated)\n"
             << "\n"
             << "  xi-2     = " << xi_m2   << "\n"
             << "  f(xi-2)  = " << f_xi_m2 << "\n"
             << "  f'(xi)   = " << bddAcc << " (more accurate)\n";
        printLine();
    }

    int n = numSteps;
    double R[10][10] = {};
    for (int k = 0; k < n; k++) R[k][0] = D1[k];

    for (int j = 1; j < n; j++) {
        for (int k = j; k < n; k++) {
            double factor = pow(4.0, j);
            R[k][j] = (factor * R[k][j-1] - R[k-1][j-1]) / (factor - 1.0);
        }
    }

    printSubHeader("Richardson's Extrapolation at BDD Truncated");
    for (int j = 1; j < n; j++) {
        cout << "\n  n = " << (j + 1) << ":\n";
        for (int k = j; k < n; k++) {
            double fac = pow(4.0, j);
            char label = 'a' + (char)(k - j);
            cout << "  R" << label << " = (" << fixed << setprecision(prec)
                 << fac << "/" << (fac - 1.0) << ") * (" << R[k][j-1]
                 << ") - (1/" << (fac - 1.0) << ") * (" << R[k-1][j-1]
                 << ") = " << R[k][j] << "\n";
        }
    }

    printSubHeader("Full Richardson Table");
    cout << setw(10) << "h";
    cout << setw(16) << "f'(h=1)";
    for (int j = 1; j < n; j++) cout << setw(16) << ("n=" + to_string(j + 1));
    cout << "\n"; printLine();
    for (int k = 0; k < n; k++) {
        cout << setw(10) << fixed << setprecision(prec) << hArr[k];
        for (int j = 0; j <= k; j++)
            cout << setw(16) << fixed << setprecision(prec) << R[k][j];
        cout << "\n";
    }
    printLine();
}

// ============================================================
//   MENUS
// ============================================================

void menuTopicSet3() {
    int choice;
    do {
        cout << "\n"; printDoubleLine();
        cout << "  TOPIC SET 3\n"; printDoubleLine();
        cout << "  1. Newton's Method\n  2. Gauss-Seidel\n  3. Lagrange Interpolation\n  0. Back\n";
        printLine(); cout << "  Select: "; cin >> choice;
        switch (choice) {
            case 1: newtonsMethod();         break;
            case 2: gaussSeidel();           break;
            case 3: lagrangeInterpolation(); break;
            case 0: break;
            default: cout << "  Invalid choice.\n";
        }
    } while (choice != 0);
}

void menuTopicSet7() { printDoubleLine(); cout << "  TOPIC SET 7\n"; printDoubleLine(); simpsons38Rule(); }
void menuTopicSet8() { printDoubleLine(); cout << "  TOPIC SET 8\n"; printDoubleLine(); numericalDifferentiation(); }

// ============================================================
//   MAIN
// ============================================================

int main() {
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);

    int choice;
    do {
        cout << "\n"; printDoubleLine();
        cout << "        NUMERICAL METHODS - Machine Problem\n"
             << "        2nd Year Computer Engineering\n"; printDoubleLine();
        cout << "  3.  Topic Set 3  -  Newton's, Gauss-Seidel, Lagrange\n"
             << "  7.  Topic Set 7  -  Simpson's 3/8 Rule\n"
             << "  8.  Topic Set 8  -  BDD + Richardson Extrapolation\n"
             << "  0.  Exit\n";
        printLine(); cout << "  Your choice: "; cin >> choice;

        switch (choice) {
            case 3: menuTopicSet3(); break;
            case 7: menuTopicSet7(); break;
            case 8: menuTopicSet8(); break;
            case 0: cout << "\n"; printDoubleLine(); cout << "  Goodbye.\n"; printDoubleLine(); break;
            default: cout << "  Invalid choice. Please enter 3, 7, 8, or 0.\n";
        }
    } while (choice != 0);

    return 0;
}