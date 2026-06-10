% Метод Рунге-Кутта 4-го порядку + формула трапецій

clc;
clear;
close all;

fprintf('Оберіть приклад для тестування:\n');
fprintf('1 - Приклад 1 (точний розв''язок y = x + e^x)\n');
fprintf('2 - Приклад 2 (точний розв''язок y = tan(x))\n');
example_choice = input('Введіть номер прикладу (1 або 2): ');

if example_choice ~= 1 && example_choice ~= 2
    error('Неправильний вибір! Перезапустіть програму і введіть 1 або 2.');
end

% -------------------------- додаткові функції --------------------------

function dpdx = f(x, y, p, integral_val, example_choice)
    if example_choice == 1
        % Приклад 1: p' = 2 + 2x + x^2 - x^2*e^x - e^(2x) + integral
        dpdx = 2 + 2*x + x^2 - x^2 * exp(x) - exp(2*x) + integral_val;
    else
        % Приклад 2: p' = 2*y*p - x + integral
        dpdx = 2 * y * p - x + integral_val;
    end
end

function integral_val = compute_kernel_integral(x_nodes, y_nodes, p_nodes, current_x, example_choice)
    integral_val = 0;
    m = length(x_nodes);
    if m < 2
        return;
    end

    f_vals = zeros(1, m);
    for j = 1:m
        t = x_nodes(j);
        if example_choice == 1
            f_vals(j) = exp(current_x - t) * (y_nodes(j)^2);
        else
            f_vals(j) = p_nodes(j) / (1 + y_nodes(j)^2);
        end
    end

    for j = 1:m-1
        dt = x_nodes(j+1) - x_nodes(j);
        integral_val = integral_val + (dt / 2) * (f_vals(j) + f_vals(j+1));
    end
end

% -------------------------- програма --------------------------

tic;

a = 0;
b = 1;
n = 100;

h = (b - a) / n;
x_vals = linspace(a, b, n + 1);

y_vals = zeros(1, n + 1);
p_vals = zeros(1, n + 1);

% -------------------------- початкові умови --------------------------
if example_choice == 1
    y_vals(1) = 1;
    p_vals(1) = 2;
else
    y_vals(1) = 0;
    p_vals(1) = 1;
end

% -------------------------- основний цикл --------------------------
for i = 1:n
    xi = x_vals(i);
    yi = y_vals(i);
    pi = p_vals(i);

    x_nodes = x_vals(1:i);
    y_nodes = y_vals(1:i);
    p_nodes = p_vals(1:i);

    % ---------------- k1 ----------------
    z1 = compute_kernel_integral(x_nodes, y_nodes, p_nodes, xi, example_choice);
    k1_y = h * pi;
    k1_p = h * f(xi, yi, pi, z1, example_choice);

    % ---------------- k2 ----------------
    x_mid = xi + h/2;
    y_mid1 = yi + 0.5 * k1_y;
    p_mid1 = pi + 0.5 * k1_p;

    z1_xi = compute_kernel_integral(x_nodes, y_nodes, p_nodes, x_mid, example_choice);
    if example_choice == 1
        f_xi = exp(x_mid - xi) * (yi^2);
        f_mid1 = exp(x_mid - x_mid) * (y_mid1^2);
    else
        f_xi = pi / (1 + yi^2);
        f_mid1 = p_mid1 / (1 + y_mid1^2);
    end
    z2 = z1_xi + (h / 4) * (f_xi + f_mid1);

    k2_y = h * p_mid1;
    k2_p = h * f(x_mid, y_mid1, p_mid1, z2, example_choice);

    % ---------------- k3 ----------------
    y_mid2 = yi + 0.5 * k2_y;
    p_mid2 = pi + 0.5 * k2_p;

    if example_choice == 1
        f_mid2 = exp(x_mid - x_mid) * (y_mid2^2);
    else
        f_mid2 = p_mid2 / (1 + y_mid2^2);
    end
    z3 = z1_xi + (h / 4) * (f_xi + f_mid2);

    k3_y = h * p_mid2;
    k3_p = h * f(x_mid, y_mid2, p_mid2, z3, example_choice);

    % ---------------- k4 ----------------
    x_end = xi + h;
    y_end = yi + k3_y;
    p_end = pi + k3_p;

    z1_end = compute_kernel_integral(x_nodes, y_nodes, p_nodes, x_end, example_choice);
    if example_choice == 1
        f_end = exp(x_end - x_end) * (y_end^2);
    else
        f_end = p_end / (1 + y_end^2);
    end
    z4 = z1_end + (h / 2) * (f_xi + f_end);

    k4_y = h * p_end;
    k4_p = h * f(x_end, y_end, p_end, z4, example_choice);

    y_vals(i + 1) = yi + (1/6) * (k1_y + 2*k2_y + 2*k3_y + k4_y);
    p_vals(i + 1) = pi + (1/6) * (k1_p + 2*k2_p + 2*k3_p + k4_p);
end

execution_time = toc;

% -------------------------- точний розв’язок --------------------------
if example_choice == 1
    y_exact = x_vals + exp(x_vals);
else
    y_exact = tan(x_vals);
end

errors = abs(y_vals - y_exact);

% -------------------------- результати --------------------------
fprintf('\nМетод Рунге-Кутта(Формула трапецій):\n');
fprintf(' ┌────────┬──────────────┬───────────────┬───────────────┐\n');
fprintf(' │   x    │ y (наближене)│    y (точне)  │    похибка    │\n');
fprintf(' ├────────┼──────────────┼───────────────┼───────────────┤\n');
for i = 1:length(x_vals)
    fprintf(' │ %.4f │ %.9f  │ %.9f   │ %.9f   │\n', ...
        x_vals(i), ...
        y_vals(i), ...
        y_exact(i), ...
        errors(i));
end
fprintf(' └────────┴──────────────┴───────────────┴───────────────┘\n');

[max_err, idx] = max(errors);
fprintf('\nМаксимальна похибка: %.10f при x = %.4f\n', max_err, x_vals(idx));
fprintf('Час виконання: %.6f секунд\n', execution_time);

% -------------------------- похибки --------------------------
rel_errors = errors ./ abs(y_exact) * 100;
rel_errors(isnan(rel_errors) | isinf(rel_errors)) = 0;

[max_abs_err, idx_abs] = max(errors);
[max_rel_err, idx_rel] = max(rel_errors);

fprintf('\nМаксимальні похибки при n = %.0f:\n', n);
fprintf('┌─────────────────────────────┬──────────────┬────────────┐\n');
fprintf('│ Тип похибки                 │ Значення     │ x          │\n');
fprintf('├─────────────────────────────┼──────────────┼────────────┤\n');
fprintf('│ Абсолютна похибка (макс)    │ %.10f │ %.4f     │\n', max_abs_err, x_vals(idx_abs));
fprintf('│ Відносна похибка (макс, %%)  │ %.10f │ %.4f     │\n', max_rel_err, x_vals(idx_rel));
fprintf('└─────────────────────────────┴──────────────┴────────────┘\n');

% -------------------------- графіки --------------------------
figure;
plot(x_vals, y_vals, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Наближений розв''язок');
hold on;
plot(x_vals, y_exact, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Точний розв''язок');
xlabel('x');
ylabel('y');
title(sprintf('Метод Рунге-Кутта 4-го порядку, формула трапецій (Приклад %d)', example_choice));
legend('Location', 'northwest');
grid on;

figure;
plot(x_vals, errors, 'c-', 'LineWidth', 1.5);
xlabel('x');
ylabel('Похибка');
title(sprintf('Абсолютна похибка (Приклад %d)', example_choice));
grid on;
