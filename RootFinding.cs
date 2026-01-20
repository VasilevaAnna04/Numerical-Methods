using System;

namespace NumMethods
{
    public static class RootFinding
    {
        /// <summary>
        /// Метод половинного деления
        /// </summary>
        public static double Bisection(double a, double b, double eps, Function1D f)
        {
            if (f(a) * f(b) >= 0)
                throw new ArgumentException("Функция должна иметь разные знаки на концах отрезка");

            double fa = f(a);
            double fb = f(b);
            double c;

            while (Math.Abs(b - a) > eps)
            {
                c = (a + b) / 2;
                double fc = f(c);

                if (fa * fc < 0)
                {
                    b = c;
                    fb = fc;
                }
                else
                {
                    a = c;
                    fa = fc;
                }
            }

            return (a + b) / 2;
        }

        /// <summary>
        /// Метод Ньютона
        /// </summary>
        public static double Newton(double x0, double eps, Function1D f, Function1D df = null)
        {
            double x = x0;
            double fx = f(x);
            int maxIterations = 1000;
            int iteration = 0;

            // Если производная не предоставлена, используем численное дифференцирование
            if (df == null)
                df = x => (f(x + eps) - f(x - eps)) / (2 * eps);

            while (Math.Abs(fx) > eps && iteration < maxIterations)
            {
                double derivative = df(x);
                if (Math.Abs(derivative) < eps)
                    throw new InvalidOperationException("Производная близка к нулю");

                x = x - fx / derivative;
                fx = f(x);
                iteration++;
            }

            if (iteration == maxIterations)
                throw new InvalidOperationException("Превышено максимальное количество итераций");

            return x;
        }

        /// <summary>
        /// Метод простых итераций
        /// </summary>
        public static double FixedPoint(double x0, double eps, Function1D phi)
        {
            double x = x0;
            double prevX;
            int maxIterations = 1000;
            int iteration = 0;

            do
            {
                prevX = x;
                x = phi(x);
                iteration++;
            }
            while (Math.Abs(x - prevX) > eps && iteration < maxIterations);

            if (iteration == maxIterations)
                throw new InvalidOperationException("Превышено максимальное количество итераций");

            return x;
        }

        /// <summary>
        /// Метод секущих
        /// </summary>
        public static double Secant(double x0, double x1, double eps, Function1D f)
        {
            double xPrev = x0;
            double xCurr = x1;
            double fPrev = f(xPrev);
            double fCurr = f(xCurr);
            int maxIterations = 1000;
            int iteration = 0;

            while (Math.Abs(fCurr) > eps && iteration < maxIterations)
            {
                if (Math.Abs(fCurr - fPrev) < eps)
                    throw new InvalidOperationException("Знаменатель близок к нулю");

                double xNext = xCurr - fCurr * (xCurr - xPrev) / (fCurr - fPrev);

                xPrev = xCurr;
                fPrev = fCurr;
                xCurr = xNext;
                fCurr = f(xCurr);
                iteration++;
            }

            if (iteration == maxIterations)
                throw new InvalidOperationException("Превышено максимальное количество итераций");

            return xCurr;
        }
    }
}