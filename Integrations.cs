using System;

namespace NumMethods
{
    /// <summary>
    /// Делегат для функции одной переменной
    /// </summary>
    public delegate double Function1D(double x);

    /// <summary>
    /// Делегат для функции двух переменных
    /// </summary>
    public delegate double Function2D(double x, double y);

    public static class Integration
    {
        /// <summary>
        /// Метод прямоугольников 
        /// </summary>
        public static double Rectangle(double a, double b, double eps, Function1D f)
        {
            int n = 1;
            double prevResult, currentResult = 0;

            do
            {
                prevResult = currentResult;
                currentResult = 0;
                double h = (b - a) / n;

                for (int i = 0; i < n; i++)
                {
                    double x = a + (i + 0.5) * h;
                    currentResult += f(x);
                }

                currentResult *= h;
                n *= 2;
            }
            while (Math.Abs(currentResult - prevResult) > eps);

            return currentResult;
        }

        /// <summary>
        /// Метод трапеций
        /// </summary>
        public static double Trapezoidal(double a, double b, double eps, Function1D f)
        {
            int n = 1;
            double prevResult, currentResult = 0;

            do
            {
                prevResult = currentResult;
                currentResult = (f(a) + f(b)) / 2;
                double h = (b - a) / n;

                for (int i = 1; i < n; i++)
                {
                    double x = a + i * h;
                    currentResult += f(x);
                }

                currentResult *= h;
                n *= 2;
            }
            while (Math.Abs(currentResult - prevResult) > eps);

            return currentResult;
        }

        /// <summary>
        /// Метод Симпсона 
        /// </summary>
        public static double Simpson(double a, double b, double eps, Function1D f)
        {
            int n = 2;
            double prevResult, currentResult = 0;

            do
            {
                prevResult = currentResult;
                currentResult = f(a) + f(b);
                double h = (b - a) / n;

                for (int i = 1; i < n; i++)
                {
                    double x = a + i * h;
                    currentResult += (i % 2 == 0) ? 2 * f(x) : 4 * f(x);
                }

                currentResult *= h / 3;
                n *= 2;
            }
            while (Math.Abs(currentResult - prevResult) > eps);

            return currentResult;
        }

        /// <summary>
        /// Метод Симпсона для двойного интеграла
        /// </summary>
        public static double Simpson2D(double ax, double bx, double ay, double by, double eps, Function2D f)
        {
            int nx = 2, ny = 2;
            double prevResult = 0, result = 0;

            while (true)
            {
                double hx = (bx - ax) / nx;
                double hy = (by - ay) / ny;
                double sum = 0;

                for (int i = 0; i <= nx; i++)
                {
                    for (int j = 0; j <= ny; j++)
                    {
                        double x = ax + i * hx;
                        double y = ay + j * hy;

                        double weightX = (i == 0 || i == nx) ? 1 : (i % 2 == 0) ? 2 : 4;
                        double weightY = (j == 0 || j == ny) ? 1 : (j % 2 == 0) ? 2 : 4;

                        sum += weightX * weightY * f(x, y);
                    }
                }

                result = sum * hx * hy / 9;

                if (Math.Abs(result - prevResult) < eps)
                    break;

                prevResult = result;
                nx *= 2;
                ny *= 2;
            }

            return result;
        }
    }
}