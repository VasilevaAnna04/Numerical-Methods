using System;

namespace NumMethods
{
    /// <summary>
    /// Делегат для правой части дифференциального уравнения
    /// </summary>
    public delegate Vector DifferentialEquation(double t, Vector x);

    public static class DifferentialEquations
    {
        /// <summary>
        /// Метод Эйлера
        /// </summary>
        public static Matrix Euler(double t0, double tEnd, Vector x0, int steps, DifferentialEquation f)
        {
            int n = x0.Size;
            double dt = (tEnd - t0) / steps;
            Matrix result = new Matrix(n + 1, steps + 1);

            Vector currentX = x0.Copy();
            double currentT = t0;

            // Запись начальных условий
            result[0, 0] = currentT;
            for (int i = 0; i < n; i++)
                result[i + 1, 0] = currentX[i];

            for (int k = 1; k <= steps; k++)
            {
                Vector derivative = f(currentT, currentX);
                currentX = currentX + derivative * dt;
                currentT += dt;

                result[0, k] = currentT;
                for (int i = 0; i < n; i++)
                    result[i + 1, k] = currentX[i];
            }

            return result;
        }

        /// <summary>
        /// Метод Рунге-Кутты 2-го порядка
        /// </summary>
        public static Matrix RungeKutta2(double t0, double tEnd, Vector x0, int steps, DifferentialEquation f)
        {
            int n = x0.Size;
            double dt = (tEnd - t0) / steps;
            Matrix result = new Matrix(n + 1, steps + 1);

            Vector currentX = x0.Copy();
            double currentT = t0;

            result[0, 0] = currentT;
            for (int i = 0; i < n; i++)
                result[i + 1, 0] = currentX[i];

            for (int k = 1; k <= steps; k++)
            {
                Vector k1 = f(currentT, currentX);
                Vector k2 = f(currentT + dt, currentX + k1 * dt);

                currentX = currentX + (k1 + k2) * (dt / 2.0);
                currentT += dt;

                result[0, k] = currentT;
                for (int i = 0; i < n; i++)
                    result[i + 1, k] = currentX[i];
            }

            return result;
        }

        /// <summary>
        /// Метод Рунге-Кутты 4-го порядка
        /// </summary>
        public static Matrix RungeKutta4(double t0, double tEnd, Vector x0, int steps, DifferentialEquation f)
        {
            int n = x0.Size;
            double dt = (tEnd - t0) / steps;
            Matrix result = new Matrix(n + 1, steps + 1);

            Vector currentX = x0.Copy();
            double currentT = t0;

            result[0, 0] = currentT;
            for (int i = 0; i < n; i++)
                result[i + 1, 0] = currentX[i];

            for (int k = 1; k <= steps; k++)
            {
                Vector k1 = f(currentT, currentX);
                Vector k2 = f(currentT + dt / 2, currentX + k1 * (dt / 2));
                Vector k3 = f(currentT + dt / 2, currentX + k2 * (dt / 2));
                Vector k4 = f(currentT + dt, currentX + k3 * dt);

                currentX = currentX + (k1 + 2 * k2 + 2 * k3 + k4) * (dt / 6);
                currentT += dt;

                result[0, k] = currentT;
                for (int i = 0; i < n; i++)
                    result[i + 1, k] = currentX[i];
            }

            return result;
        }

        /// <summary>
        /// Метод Адамса 
        /// </summary>
        public static Matrix Adams(double t0, double tEnd, Vector x0, int steps, DifferentialEquation f)
        {
            int n = x0.Size;
            double dt = (tEnd - t0) / steps;

            // Начальные точки методом Рунге-Кутты 4-го порядка
            Vector[] x = new Vector[4];
            double[] t = new double[4];
            Vector[] fValues = new Vector[4];

            x[0] = x0.Copy();
            t[0] = t0;
            fValues[0] = f(t[0], x[0]);

            for (int i = 1; i < 4; i++)
            {
                t[i] = t[i - 1] + dt;
                Matrix rk4 = RungeKutta4(t[i - 1], t[i], x[i - 1], 1, f);
                x[i] = new Vector(n);
                for (int j = 0; j < n; j++)
                    x[i][j] = rk4[j + 1, 1];
                fValues[i] = f(t[i], x[i]);
            }

            // Основной цикл метода Адамса
            Matrix result = new Matrix(n + 1, steps + 1);
            for (int i = 0; i < 4; i++)
            {
                result[0, i] = t[i];
                for (int j = 0; j < n; j++)
                    result[j + 1, i] = x[i][j];
            }

            for (int i = 4; i <= steps; i++)
            {
                t[i % 4] = t[(i - 1) % 4] + dt;
                Vector prediction = x[(i - 1) % 4] + dt * (
                    55 * fValues[(i - 1) % 4] / 24 -
                    59 * fValues[(i - 2) % 4] / 24 +
                    37 * fValues[(i - 3) % 4] / 24 -
                    9 * fValues[(i - 4) % 4] / 24);

                Vector correction = x[(i - 1) % 4] + dt * (
                    9 * f(t[i % 4], prediction) / 24 +
                    19 * fValues[(i - 1) % 4] / 24 -
                    5 * fValues[(i - 2) % 4] / 24 +
                    fValues[(i - 3) % 4] / 24);

                x[i % 4] = correction;
                fValues[i % 4] = f(t[i % 4], x[i % 4]);

                result[0, i] = t[i % 4];
                for (int j = 0; j < n; j++)
                    result[j + 1, i] = x[i % 4][j];
            }

            return result;
        }
    }
}