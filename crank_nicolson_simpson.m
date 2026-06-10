% Метод Кранка-Ніколсон + формула Сімпсона + кубічні сплайни + метод Ньютона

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

function integral_val = simpson_spline(current_x, x_hist, y_hist, p_hist, example_choice)
    m = length(x_hist);
    if m < 2
        integral_val = 0;
        return;
    end

    num_pts = 11;
    t_vals = linspace(0, current_x, num_pts);

    pp_y = spline(x_hist, y_hist);
    pp_p = spline(x_hist, p_hist);

    y_t = ppval(pp_y, t_vals);
    p_t = ppval(pp_p, t_vals);

    g = zeros(1, num_pts);
    for j = 1:num_pts
        t = t_vals(j);
        if example_choice == 1
            g(j) = exp(current_x - t) * (y_t(j)^2);
        else
            g(j) = p_t(j) / (1 + y_t(j)^2);
        end
    end

    hloc = (t_vals(end) - t_vals(1)) / (num_pts - 1);
    integral_val = (hloc / 3) * (g(1) + 4*sum(g(2:2:end-1)) + 2*sum(g(3:2:end-2)) + g(end));
end

% -------------------------- Вектор-функція нев'язок F --------------------------

function F_val = F_system(YP_new, xi, yi, pi, xi1, h, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice)
    y1 = YP_new(1);
    p1 = YP_new(2);

    z_old = simpson_spline(xi, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice);

    x_nodes_next = [x_nodes_hist, xi1];
    y_nodes_next = [y_nodes_hist, y1];
    p_nodes_next = [p_nodes_hist, p1];
    z_new = simpson_spline(xi1, x_nodes_next, y_nodes_next, p_nodes_next, example_choice);

    f0 = y1 - yi - (h / 2) * (pi + p1);
    f1 = p1 - pi - (h / 2) * (f(xi, yi, pi, z_old, example_choice) + f(xi1, y1, p1, z_new, example_choice));

    F_val = [f0; f1];
end

% -------------------------- Чисельний Якобіан --------------------------

function J = JF_system(YP_new, xi, yi, pi, xi1, h, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice)
    eps_val = 1e-6;
    F0 = F_system(YP_new, xi, yi, pi, xi1, h, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice);
    J = zeros(2, 2);

    for k = 1:2
        YP_eps = YP_new;
        YP_eps(k) = YP_eps(k) + eps_val;

        F_eps = F_system(YP_eps, xi, yi, pi, xi1, h, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice);
        J(:, k) = (F_eps - F0) / eps_val;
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
    xi1 = x_vals(i+1);

    yi = y_vals(i);
    pi = p_vals(i);

    x_nodes_hist = x_vals(1:i);
    y_nodes_hist = y_vals(1:i);
    p_nodes_hist = p_vals(1:i);

    z_i = simpson_spline(xi, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice);
    y_pred = yi + h * pi;
    p_pred = pi + h * f(xi, yi, pi, z_i, example_choice);
    YP = [y_pred; p_pred];

    tol = 1e-4;
    max_iter = 50;
    converged = false;

    for k = 1:max_iter
        F_val = F_system(YP, xi, yi, pi, xi1, h, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice);
        J_val = JF_system(YP, xi, yi, pi, xi1, h, x_nodes_hist, y_nodes_hist, p_nodes_hist, example_choice);

        delta = J_val \ (-F_val);
        YP = YP + delta;

        if norm(delta, Inf) < tol
            converged = true;
            break;
        end
    end

    if ~converged
        warning('Метод Ньютона не збігся на кроці %d', i);
    end

    y_vals(i+1) = YP(1);
    p_vals(i+1) = YP(2);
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
fprintf('\nМетод Кранка-Ніколсон (Сімпсон + кубічні сплайни + метод Ньютона):\n');
fprintf(' ┌────────┬──────────────┬───────────────┬───────────────┐\n');
fprintf(' │   x    │ y (наближене)│    y (точне)  │    похибка    │\n');
fprintf(' ├────────┼──────────────┼───────────────┼───────────────┤\n');
for i = 1:length(x_vals)
    fprintf(' │ %.4f │ %.9f  │ %.9f   │ %.9f   │\n', ...
        x_vals(i), y_vals(i), y_exact(i), errors(i));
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
plot(x_vals, y_vals, 'k-', 'LineWidth', 1.5, 'DisplayName', 'Наближений розв''язок');
hold on;
plot(x_vals, y_exact, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Точний розв''язок');
xlabel('x');
ylabel('y');
title(sprintf('Метод Кранка-Ніколсон, формула Сімпсона (Приклад %d)', example_choice));
legend('Location', 'northwest');
grid on;

figure;
plot(x_vals, errors, 'b-', 'LineWidth', 1.5);
xlabel('x');
ylabel('Похибка');
title(sprintf('Абсолютна похибка (Приклад %d)', example_choice));
grid on;
