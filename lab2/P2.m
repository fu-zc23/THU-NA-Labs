% 第二章上机题2：牛顿法与牛顿下山法

% 牛顿法
function [x, iter] = newton(f, df, x0, tol, maxIter)
    x = x0;
    iter = 0;
    for k = 1:maxIter
        fx = f(x);
        dfx = df(x);
        if abs(dfx) < eps
            error('导数为零，停止')
        end

        x_new = x - fx / dfx;
        fprintf('  iter %2d: x = %13.10f, f(x) = %9.2e\n', k, x_new, f(x_new));
        if abs(x_new - x) < tol || abs(f(x_new)) < tol
            x = x_new;
            iter = k;
            break;
        end
        x = x_new;
    end
end

% 阻尼牛顿法（牛顿下山法）
function [x, iter] = newton_damped(f, df, x0, tol, maxIter)
    x = x0;
    iter = 0;
    for k = 1:maxIter
        fx = f(x);
        dfx = df(x);
        if abs(dfx) < eps
            error('导数为零，停止')
        end

        d = -fx / dfx;      % 牛顿方向
        fx_abs = abs(fx);   % 当前函数值

        % 下山
        i = 1;
        while true
            lambda = 1 / i; % 下山因子
            x_new = x + lambda * d;
            if abs(f(x_new)) < fx_abs
                break;
            end
            i = i + 1;
            if i > 1000
                error('下山失败')
            end
        end

        fprintf('  iter %2d: x = %13.10f, f(x) = %9.2e, lambda = %.6f\n', ...
                k, x_new, f(x_new), lambda);
        if abs(x_new - x) < tol || abs(f(x_new)) < tol
            x = x_new;
            iter = k;
            break;
        end
        x = x_new;
    end
end

% 定义函数及导数
f1  = @(x) x^3 - 2*x + 2;
df1 = @(x) 3*x^2 - 2;
f2  = @(x) -x^3 + 5*x;
df2 = @(x) -3*x^2 + 5;

tol = 1e-6;
maxIter = 100;


fprintf('========== 方程 (1) ==========\n');
x0 = 0;
fprintf('\n--- 牛顿法 ---\n');
[x_n, iter_n] = newton(f1, df1, x0, tol, maxIter);
fprintf('\n--- 牛顿下山法 ---\n');
[x_dn, iter_dn] = newton_damped(f1, df1, x0, tol, maxIter);

x_fzero = fzero(f1, 0);
fprintf('\n验证 (fzero结果): x = %.10f, f(x) = %.2e\n', x_fzero, f1(x_fzero));


fprintf('\n========== 方程 (2) ==========\n');
x0 = 1.35;
fprintf('\n--- 牛顿法 ---\n');
[x_n2, iter_n2] = newton(f2, df2, x0, tol, maxIter);
fprintf('\n--- 牛顿下山法 ---\n');
[x_dn2, iter_dn2] = newton_damped(f2, df2, x0, tol, maxIter);

x_fzero2 = fzero(f2, 1.35);
fprintf('\n验证 (fzero结果): x = %.10f, f(x) = %.2e\n', x_fzero2, f2(x_fzero2));