using System;

namespace NumMethods
{
    /// <summary>
    /// Класс для аппроксимации методом наименьших квадратов
    /// </summary>
    public class LeastSquares
    {
        private Vector x;
        private Vector y;
        private Function1D[] basisFunctions;
        private Vector coefficients;

        public LeastSquares(Vector x, Vector y, Function1D[] basisFunctions)
        {
            if (x.Size != y.Size)
                throw new ArgumentException("Размеры векторов x и y должны совпадать");

            this.x = x.Copy();
            this.y = y.Copy();
            this.basisFunctions = basisFunctions;
            CalculateCoefficients();
        }

        private void CalculateCoefficients()
        {
            int n = x.Size;
            int m = basisFunctions.Length;

            // Построение матрицы плана
            Matrix A = new Matrix(n, m);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < m; j++)
                    A[i, j] = basisFunctions[j](x[i]);

            // Решение нормальной системы уравнений
            Matrix ATA = A.Transpose() * A;
            Vector ATy = A.Transpose() * y;
            coefficients = Matrix.SolveCholesky(ATA, ATy);
        }

        public Vector Coefficients => coefficients.Copy();

        /// <summary>
        /// Вычисление значения аппроксимирующей функции в точке
        /// </summary>
        public double ValueAt(double xPoint)
        {
            double result = 0;
            for (int i = 0; i < basisFunctions.Length; i++)
                result += coefficients[i] * basisFunctions[i](xPoint);
            return result;
        }

        /// <summary>
        /// Вычисление среднеквадратичной ошибки
        /// </summary>
        public double MeanSquaredError()
        {
            double sum = 0;
            for (int i = 0; i < x.Size; i++)
            {
                double error = y[i] - ValueAt(x[i]);
                sum += error * error;
            }
            return Math.Sqrt(sum / x.Size);
        }
    }
}