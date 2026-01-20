using System;

namespace NumMethods
{
    public class Vector
    {
        private int size;
        private double[] data;
        private static readonly Random rnd = new Random();
        public int Size => size;

        /// <summary>
        /// Индексатор для доступа к элементам вектора
        /// </summary>
        public double this[int index]
        {
            get => data[index];
            set => data[index] = value;
        }

        public Vector(int size)
        {
            this.size = size;
            data = new double[size];
        }

        public Vector(double[] values)
        {
            size = values.Length;
            data = new double[size];
            Array.Copy(values, data, size);
        }

        public Vector Copy()
        {
            return new Vector(data);
        }

        /// <summary>
        /// Евклидова норма вектора
        /// </summary>
        public double EuclideanNorm()
        {
            double sum = 0;
            for (int i = 0; i < size; i++)
                sum += data[i] * data[i];
            return Math.Sqrt(sum);
        }

        /// <summary>
        /// Максимальная норма вектора (максимальный по модулю элемент)
        /// </summary>
        public double MaxNorm()
        {
            double max = 0;
            for (int i = 0; i < size; i++)
                if (Math.Abs(data[i]) > max)
                    max = Math.Abs(data[i]);
            return max;
        }

        /// <summary>
        /// Манхэттенская норма вектора (сумма модулей элементов)
        /// </summary>
        public double ManhattanNorm()
        {
            double sum = 0;
            for (int i = 0; i < size; i++)
                sum += Math.Abs(data[i]);
            return sum;
        }

        /// <summary>
        /// Скалярное произведение векторов
        /// </summary>
        public double Dot(Vector other)
        {
            if (size != other.size)
                throw new ArgumentException("Размеры векторов не совпадают");

            double result = 0;
            for (int i = 0; i < size; i++)
                result += data[i] * other.data[i];
            return result;
        }

        /// <summary>
        /// Нормализация вектора (приведение к единичной длине)
        /// </summary>
        public Vector Normalize()
        {
            double norm = EuclideanNorm();
            if (norm == 0)
                return new Vector(size);

            Vector result = new Vector(size);
            for (int i = 0; i < size; i++)
                result[i] = data[i] / norm;
            return result;
        }

        /// <summary>
        /// Создание случайного нормализованного вектора
        /// </summary>
        public static Vector RandomNormalized(int size)
        {
            Vector result = new Vector(size);
            for (int i = 0; i < size; i++)
                result[i] = (rnd.NextDouble() - 0.5) * 2.0;
            return result.Normalize();
        }

        /// <summary>
        /// Вывод вектора в консоль
        /// </summary>
        public void Print()
        {
            Console.Write("(");
            for (int i = 0; i < size - 1; i++)
                Console.Write($"{data[i]:F4}; ");
            Console.Write($"{data[size - 1]:F4})");
            Console.WriteLine();
        }

        // Операторы
        public static Vector operator +(Vector a, Vector b)
        {
            if (a.size != b.size)
                throw new ArgumentException("Размеры векторов не совпадают");

            Vector result = new Vector(a.size);
            for (int i = 0; i < a.size; i++)
                result[i] = a[i] + b[i];
            return result;
        }

        public static Vector operator -(Vector a, Vector b)
        {
            if (a.size != b.size)
                throw new ArgumentException("Размеры векторов не совпадают");

            Vector result = new Vector(a.size);
            for (int i = 0; i < a.size; i++)
                result[i] = a[i] - b[i];
            return result;
        }

        public static Vector operator *(Vector v, double scalar)
        {
            Vector result = new Vector(v.size);
            for (int i = 0; i < v.size; i++)
                result[i] = v[i] * scalar;
            return result;
        }

        public static Vector operator *(double scalar, Vector v) => v * scalar;

        public static Vector operator /(Vector v, double scalar)
        {
            if (scalar == 0)
                throw new DivideByZeroException("Деление на ноль");

            Vector result = new Vector(v.size);
            for (int i = 0; i < v.size; i++)
                result[i] = v[i] / scalar;
            return result;
        }

        public static double operator *(Vector a, Vector b) => a.Dot(b);
    }
}