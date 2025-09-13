#include <iostream>
#include <cmath>
#include <stdexcept>
#include <cstdlib>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * Решает уравнение Кеплера: E - e * sin(E) = M
 * методом Ньютона (методом касательных)
 *
 * @param M - средняя аномалия (в радианах)
 * @param e - эксцентриситет орбиты (0 <= e < 1)
 * @param tolerance - требуемая точность
 * @param max_iterations - максимальное количество итераций
 * @return эксцентрическую аномалию E (в радианах)
 */
double solveKeplerEquation(double M, double e, double tolerance = 1e-12, int max_iterations = 100)
{
    // Проверка корректности входных параметров
    if (e < 0.0 || e >= 1.0)
    {
        throw std::invalid_argument("Эксцентриситет должен быть в диапазоне [0, 1)");
    }

    if (max_iterations <= 0)
    {
        throw std::invalid_argument("Максимальное количество итераций должно быть положительным");
    }

    const double two_pi = 2.0 * M_PI;

    // Нормализация средней аномалии в диапазон [0, 2π)
    M = std::fmod(M, two_pi);
    if (M < 0.0)
    {
        M += two_pi;
    }

    // Начальное приближение
    double E = M; // Простое начальное приближение

    // Для эксцентриситета близкого к 1 можно использовать лучшее начальное приближение
    if (e > 0.8)
    {
        E = M_PI; // Более устойчивое начальное приближение для высоких эксцентриситетов
    }

    int iteration = 0;
    double delta;

    do
    {
        // Функция: f(E) = E - e * sin(E) - M
        double f = E - e * std::sin(E) - M;

        // Производная: f'(E) = 1 - e * cos(E)
        double f_prime = 1.0 - e * std::cos(E);

        // Проверка на нулевую производную (деление на ноль)
        if (std::abs(f_prime) < tolerance)
        {
            throw std::runtime_error("Производная близка к нулю, метод Ньютона не сходится");
        }

        // Формула Ньютона: E_{n+1} = E_n - f(E_n)/f'(E_n)
        delta = f / f_prime;
        E -= delta;

        iteration++;

        // Проверка на превышение максимального количества итераций
        if (iteration >= max_iterations)
        {
            throw std::runtime_error("Превышено максимальное количество итераций");
        }

    } while (std::abs(delta) > tolerance);

    return E;
}

// Альтернативная версия с улучшенным начальным приближением
double solveKeplerEquationImproved(double M, double e, double tolerance = 1e-12, int max_iterations = 50)
{
    const double two_pi = 2.0 * M_PI;

    // Нормализация M
    M = std::fmod(M, two_pi);
    if (M < 0.0)
        M += two_pi;

    // Улучшенное начальное приближение
    double E;
    if (e < 0.8)
    {
        E = M;
    }
    else
    {
        E = M_PI; // Для высоких эксцентриситетов
    }

    // Итерация Ньютона
    for (int i = 0; i < max_iterations; i++)
    {
        double f = E - e * std::sin(E) - M;
        double f_prime = 1.0 - e * std::cos(E);

        if (std::abs(f_prime) < tolerance)
        {
            break; // Избегаем деления на ноль
        }

        double delta = f / f_prime;
        E -= delta;

        if (std::abs(delta) < tolerance)
        {
            break; // Достигнута требуемая точность
        }
    }

    return E;
}

// Пример использования
int main()
{
    setlocale(LC_ALL, "rus");
    try
    {
        // Тестовые примеры
        double M = 1.0; // Средняя аномалия в радианах
        double e = 0.5; // Эксцентриситет

        double E = solveKeplerEquation(M, e);

        std::cout << "Средняя аномалия M = " << M << " рад" << std::endl;
        std::cout << "Эксцентриситет e = " << e << std::endl;
        std::cout << "Эксцентрическая аномалия E = " << E << " рад" << std::endl;
        std::cout << "Проверка: E - e*sin(E) = " << E - e * std::sin(E) << " (должно быть ≈ " << M << ")" << std::endl;

        // Дополнительные тесты
        std::cout << "\nДополнительные тесты:" << std::endl;
        double test_cases[][2] = {
            {0.0, 0.1},
            {M_PI / 4, 0.2},
            {M_PI / 2, 0.5},
            {M_PI, 0.8},
            {3 * M_PI / 2, 0.9}};

        for (auto &test : test_cases)
        {
            double test_M = test[0];
            double test_e = test[1];
            double test_E = solveKeplerEquation(test_M, test_e);

            double error = std::abs(test_E - test_e * std::sin(test_E) - test_M);
            std::cout << "M=" << test_M << ", e=" << test_e
                      << " -> E=" << test_E
                      << ", ошибка=" << error
                      << std::endl;
        }
    }
    catch (const std::exception &e)
    {
        std::cerr << "Ошибка: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}