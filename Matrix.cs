using System;

namespace NumMethods
{
    public class Matrix
    {
        private int rows;
        private int columns;
        private double[,] data;

        public int Rows => rows;
        public int Columns => columns;

        /// <summary>
        /// Индексатор для доступа к элементам матрицы
        /// </summary>
        public double this[int i, int j]
        {
            get => data[i, j];
            set => data[i, j] = value;
        }

        public Matrix(int rows, int columns)
        {
            this.rows = rows;
            this.columns = columns;
            data = new double[rows, columns];
        }

        public Matrix(double[,] values)
        {
            rows = values.GetLength(0);
            columns = values.GetLength(1);
            data = new double[rows, columns];
            Array.Copy(values, data, rows * columns);
        }

        public Matrix Copy()
        {
            Matrix result = new Matrix(rows, columns);
            Array.Copy(data, result.data, rows * columns);
            return result;
        }

        public Vector GetRow(int index)
        {
            if (index < 0 || index >= rows)
                throw new IndexOutOfRangeException();

            Vector row = new Vector(columns);
            for (int j = 0; j < columns; j++)
                row[j] = data[index, j];
            return row;
        }

        public Vector GetColumn(int index)
        {
            if (index < 0 || index >= columns)
                throw new IndexOutOfRangeException();

            Vector column = new Vector(rows);
            for (int i = 0; i < rows; i++)
                column[i] = data[i, index];
            return column;
        }

        public void SetRow(int index, Vector row)
        {
            if (index < 0 || index >= rows)
                throw new IndexOutOfRangeException();
            if (row.Size != columns)
                throw new ArgumentException("Размер вектора не соответствует количеству столбцов");

            for (int j = 0; j < columns; j++)
                data[index, j] = row[j];
        }

        public void SetColumn(int index, Vector column)
        {
            if (index < 0 || index >= columns)
                throw new IndexOutOfRangeException();
            if (column.Size != rows)
                throw new ArgumentException("Размер вектора не соответствует количеству строк");

            for (int i = 0; i < rows; i++)
                data[i, index] = column[i];
        }

        /// <summary>
        /// Транспонирование матрицы
        /// </summary>
        public Matrix Transpose()
        {
            Matrix result = new Matrix(columns, rows);
            for (int i = 0; i < rows; i++)
                for (int j = 0; j < columns; j++)
                    result[j, i] = data[i, j];
            return result;
        }

        /// <summary>
        /// Умножение матрицы на вектор
        /// </summary>
        public Vector Multiply(Vector vector)
        {
            if (columns != vector.Size)
                throw new ArgumentException("Количество столбцов матрицы должно совпадать с размером вектора");

            Vector result = new Vector(rows);
            for (int i = 0; i < rows; i++)
            {
                double sum = 0;
                for (int j = 0; j < columns; j++)
                    sum += data[i, j] * vector[j];
                result[i] = sum;
            }
            return result;
        }

        public void Print()
        {
            for (int i = 0; i < rows; i++)
            {
                for (int j = 0; j < columns; j++)
                    Console.Write($"{data[i, j]:F4}\t");
                Console.WriteLine();
            }
        }

        /// <summary>
        /// Решение системы линейных уравнений методом Гаусса
        /// </summary>
        public static Vector SolveGauss(Matrix A, Vector b)
        {
            if (A.rows != A.columns)
                throw new ArgumentException("Матрица должна быть квадратной");
            if (A.rows != b.Size)
                throw new ArgumentException("Размер матрицы должен совпадать с размером вектора");

            Matrix A_copy = A.Copy();
            Vector b_copy = b.Copy();

            // Прямой ход
            for (int k = 0; k < A_copy.rows - 1; k++)
            {
                // Поиск главного элемента
                int maxRow = k;
                double maxVal = Math.Abs(A_copy[k, k]);
                for (int i = k + 1; i < A_copy.rows; i++)
                {
                    if (Math.Abs(A_copy[i, k]) > maxVal)
                    {
                        maxVal = Math.Abs(A_copy[i, k]);
                        maxRow = i;
                    }
                }

                // Перестановка строк
                if (maxRow != k)
                {
                    for (int j = k; j < A_copy.columns; j++)
                    {
                        double temp = A_copy[k, j];
                        A_copy[k, j] = A_copy[maxRow, j];
                        A_copy[maxRow, j] = temp;
                    }
                    double tempB = b_copy[k];
                    b_copy[k] = b_copy[maxRow];
                    b_copy[maxRow] = tempB;
                }

                // Исключение
                for (int i = k + 1; i < A_copy.rows; i++)
                {
                    double factor = A_copy[i, k] / A_copy[k, k];
                    for (int j = k; j < A_copy.columns; j++)
                        A_copy[i, j] -= factor * A_copy[k, j];
                    b_copy[i] -= factor * b_copy[k];
                }
            }

            // Обратный ход
            Vector x = new Vector(b_copy.Size);
            for (int i = A_copy.rows - 1; i >= 0; i--)
            {
                double sum = 0;
                for (int j = i + 1; j < A_copy.columns; j++)
                    sum += A_copy[i, j] * x[j];
                x[i] = (b_copy[i] - sum) / A_copy[i, i];
            }

            return x;
        }

        /// <summary>
        /// Решение системы методом квадратного корня (Холецкого)
        /// </summary>
        public static Vector SolveCholesky(Matrix A, Vector b)
        {
            if (A.rows != A.columns)
                throw new ArgumentException("Матрица должна быть квадратной");

            int n = A.rows;
            Matrix L = new Matrix(n, n);

            // Разложение Холецкого
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j <= i; j++)
                {
                    double sum = 0;
                    for (int k = 0; k < j; k++)
                        sum += L[i, k] * L[j, k];

                    if (i == j)
                        L[i, j] = Math.Sqrt(A[i, i] - sum);
                    else
                        L[i, j] = (A[i, j] - sum) / L[j, j];
                }
            }

            // Прямой ход: Ly = b
            Vector y = new Vector(n);
            for (int i = 0; i < n; i++)
            {
                double sum = 0;
                for (int j = 0; j < i; j++)
                    sum += L[i, j] * y[j];
                y[i] = (b[i] - sum) / L[i, i];
            }

            // Обратный ход: Lᵀx = y
            Vector x = new Vector(n);
            for (int i = n - 1; i >= 0; i--)
            {
                double sum = 0;
                for (int j = i + 1; j < n; j++)
                    sum += L[j, i] * x[j];
                x[i] = (y[i] - sum) / L[i, i];
            }

            return x;
        }

        /// <summary>
        /// Решение системы методом прогонки
        /// </summary>
        public static Vector SolveTridiagonal(Vector a, Vector b, Vector c, Vector d)
        {
            int n = b.Size;
            Vector alpha = new Vector(n);
            Vector beta = new Vector(n);
            Vector x = new Vector(n);

            // Прямой ход
            alpha[0] = -c[0] / b[0];
            beta[0] = d[0] / b[0];

            for (int i = 1; i < n - 1; i++)
            {
                double denominator = b[i] + a[i - 1] * alpha[i - 1];
                alpha[i] = -c[i] / denominator;
                beta[i] = (d[i] - a[i - 1] * beta[i - 1]) / denominator;
            }

            // Последний шаг
            beta[n - 1] = (d[n - 1] - a[n - 2] * beta[n - 2]) / (b[n - 1] + a[n - 2] * alpha[n - 2]);

            // Обратный ход
            x[n - 1] = beta[n - 1];
            for (int i = n - 2; i >= 0; i--)
                x[i] = alpha[i] * x[i + 1] + beta[i];

            return x;
        }

        /// <summary>
        /// Нахождение обратной матрицы
        /// </summary>
        public static Matrix Inverse(Matrix A)
        {
            if (A.rows != A.columns)
                throw new ArgumentException("Матрица должна быть квадратной");

            int n = A.rows;
            Matrix augmented = new Matrix(n, 2 * n);
            Matrix result = new Matrix(n, n);

            // Создание расширенной матрицы [A|I]
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                    augmented[i, j] = A[i, j];
                augmented[i, n + i] = 1;
            }

            // Метод Гаусса-Жордана
            for (int i = 0; i < n; i++)
            {
                // Поиск главного элемента
                int maxRow = i;
                for (int row = i + 1; row < n; row++)
                    if (Math.Abs(augmented[row, i]) > Math.Abs(augmented[maxRow, i]))
                        maxRow = row;

                // Перестановка строк
                if (maxRow != i)
                    for (int col = 0; col < 2 * n; col++)
                        (augmented[i, col], augmented[maxRow, col]) = (augmented[maxRow, col], augmented[i, col]);

                // Нормировка строки
                double divisor = augmented[i, i];
                if (Math.Abs(divisor) < 1e-10)
                    throw new InvalidOperationException("Матрица вырождена");

                for (int col = 0; col < 2 * n; col++)
                    augmented[i, col] /= divisor;

                // Исключение
                for (int row = 0; row < n; row++)
                {
                    if (row != i)
                    {
                        double factor = augmented[row, i];
                        for (int col = 0; col < 2 * n; col++)
                            augmented[row, col] -= factor * augmented[i, col];
                    }
                }
            }

            // Извлечение обратной матрицы
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    result[i, j] = augmented[i, n + j];

            return result;
        }

        // Операторы
        public static Vector operator *(Matrix m, Vector v) => m.Multiply(v);
        public static Matrix operator *(Matrix a, Matrix b)
        {
            if (a.columns != b.rows)
                throw new ArgumentException("Количество столбцов первой матрицы должно совпадать с количеством строк второй");

            Matrix result = new Matrix(a.rows, b.columns);
            for (int i = 0; i < a.rows; i++)
                for (int j = 0; j < b.columns; j++)
                    for (int k = 0; k < a.columns; k++)
                        result[i, j] += a[i, k] * b[k, j];
            return result;
        }
    }
}