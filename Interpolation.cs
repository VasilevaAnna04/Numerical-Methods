using System;

namespace NumMethods
{
    public class SplineInterpolation
    {
        private Vector x;
        private Vector y;
        private Vector a, b, c, d;

        public SplineInterpolation(Vector x, Vector y)
        {
            if (x.Size != y.Size)
                throw new ArgumentException("Размеры векторов x и y должны совпадать");

            this.x = x.Copy();
            this.y = y.Copy();
            CalculateCoefficients();
        }

        private void CalculateCoefficients()
        {
            int n = x.Size;
            a = new Vector(n - 1);
            b = new Vector(n - 1);
            c = new Vector(n);
            d = new Vector(n - 1);

            Vector h = new Vector(n - 1);
            for (int i = 0; i < n - 1; i++)
                h[i] = x[i + 1] - x[i];

            Matrix A = new Matrix(n, n);
            Vector B = new Vector(n);

            // Граничные условия 
            A[0, 0] = 1;
            A[n - 1, n - 1] = 1;

            for (int i = 1; i < n - 1; i++)
            {
                A[i, i - 1] = h[i - 1];
                A[i, i] = 2 * (h[i - 1] + h[i]);
                A[i, i + 1] = h[i];
                B[i] = 3 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1]);
            }

            c = Matrix.SolveGauss(A, B);

            for (int i = 0; i < n - 1; i++)
            {
                a[i] = y[i];
                b[i] = (y[i + 1] - y[i]) / h[i] - h[i] * (c[i + 1] + 2 * c[i]) / 3;
                d[i] = (c[i + 1] - c[i]) / (3 * h[i]);
            }
        }

        /// <summary>
        /// Интерполяция значения в точке
        /// </summary>
        public double Interpolate(double xi)
        {
            if (xi < x[0] || xi > x[x.Size - 1])
                throw new ArgumentOutOfRangeException("Точка находится вне диапазона интерполяции");

            // Поиск интервала
            int i = FindInterval(xi);
            double dx = xi - x[i];

            return a[i] + b[i] * dx + c[i] * dx * dx + d[i] * dx * dx * dx;
        }

        private int FindInterval(double xi)
        {
            int n = x.Size;
            int left = 0, right = n - 1;

            while (right - left > 1)
            {
                int mid = (left + right) / 2;
                if (xi >= x[mid])
                    left = mid;
                else
                    right = mid;
            }

            return left;
        }
    }
}