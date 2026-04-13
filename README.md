# Numerical Methods - Machine Problem
**2nd Year Computer Engineering**

A comprehensive C++ console application designed to solve various numerical analysis problems through iterative methods, interpolation, integration, and differentiation. This project is structured into specific "Topic Sets" representing core curriculum modules.

## 🚀 Features

### **Topic Set 3: Root Finding, Linear Systems & Interpolation**
* **Newton's Method**: Find roots of functions using an initial guess and iterative derivative-based refinement.
* **Gauss-Seidel Method**: Solve systems of linear equations using an iterative approach with augmented matrices.
* **Lagrange Interpolation**: Estimate values between known data points using Lagrange polynomials.

### **Topic Set 7: Numerical Integration**
* **Simpson's 3/8 Rule**: Calculate the approximate definite integral of a function using parabolic arcs across intervals (requires $n$ to be a multiple of 3).

### **Topic Set 8: Numerical Differentiation**
* **Backward Finite Divided Difference (BDD)**: Estimate derivatives using "Truncated" (2-point) and "More Accurate" (3-point) formulas.
* **Richardson Extrapolation**: Improve the accuracy of BDD estimates by evaluating multiple step sizes ($h$) and eliminating error terms through a refinement table.

## 🛠 Function Evaluator
The program includes a robust function parser that supports:
* **Polynomials**: Custom degree and coefficients.
* **Transcendental**: Sine, Cosine, Tangent, Exponential, and Natural Log.
* **Combined**: Complex expressions mixing all supported types.

## 💻 How to Run
1.  Ensure you have a C++ compiler (e.g., MinGW, GCC) installed.
2.  Compile the source code:
    ```bash
    g++ machineproblem.cpp -o machineproblem
    ```
3.  Execute the program:
    ```bash
    ./machineproblem
    ```

## 📊 UI Design
The application features a clean, formatted interface including:
* Step-by-step iteration tables.
* Adjustable decimal precision for outputs.
* Clear mathematical breakdowns of formula constants and multipliers.

---

### **Quick Tip for your Repo:**
Since you are using `windows.h` and `SetConsoleOutputCP(CP_UTF8)` to handle special characters (like the box-drawing borders), make sure to mention that this is optimized for **Windows** environments in your repository tags! 

Is there anything else you want to add to the README before you push?
