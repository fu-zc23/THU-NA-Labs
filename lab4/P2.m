% 第四章上机题2：线性方程组的迭代解法

% 参数设置
a = 0.5;        % 常数 a
eps_vals = [1, 0.1, 0.01, 0.001]; % epsilon 取值（第(1)问eps=1，第(2)问eps=0.1/0.01/0.001）
n_fixed = 1000;                   % 第(1)问 n=1000
n_list = [500, 700, 1000, 1200];  % 第(2)问可调整 n 观察影响

% 迭代参数
tol = 1e-5;
maxit = 150000;
omega = 1.2;     % SOR松弛因子（经验值，可调整）

% 精确解函数
y_exact = @(x, e) (1 - a)/(1 - exp(-1/e)) * (1 - exp(-x/e)) + a * x;

fprintf('===== 两点边值问题求解 =====\n');
fprintf('a = %.2f, 迭代停止条件: ||Δx||_inf < %.0e\n\n', a, tol);

for eps = eps_vals
    fprintf('========== eps = %.3f ==========\n', eps);

    if abs(eps - 1) < 1e-15
        n_vals = n_fixed;
    else
        n_vals = n_list;
    end

    for n = n_vals
        h = 1 / n;
        x = (1:n-1)' * h;   % 内点坐标
        
        % 构造三对角矩阵的三个对角向量（长度 n-1）
        d = -2 * eps * ones(n-1, 1);           % 主对角元
        dl = (eps - h/2) * ones(n-1, 1);       % 下对角元（注意 i-1 对应行 i）
        du = (eps + h/2) * ones(n-1, 1);       % 上对角元
        
        % 构造右端项 b
        b = a * h^2 * ones(n-1, 1);
        b(end) = b(end) - (eps + h/2);         % 最后一项修正，来自 y_n=1
        
        % 精确解
        y_true = y_exact(x, eps);
        
        % ----- Jacobi 迭代 -----
        y_jac = zeros(n-1, 1);
        iter_jac = 0;
        for k = 1:maxit
            y_old = y_jac;
            % 计算新值
            y_new = zeros(n-1, 1);
            % 第一行
            y_new(1) = (b(1) - du(1) * y_old(2)) / d(1);
            % 中间行
            for i = 2:n-2
                y_new(i) = (b(i) - dl(i) * y_old(i-1) - du(i) * y_old(i+1)) / d(i);
            end
            % 最后一行
            y_new(end) = (b(end) - dl(end) * y_old(end-1)) / d(end);
            y_jac = y_new;
            iter_jac = k;
            if norm(y_jac - y_old, inf) < tol
                break;
            end
        end
        err_jac = norm(y_jac - y_true, inf);
        
        % ----- Gauss-Seidel 迭代 -----
        y_gs = zeros(n-1, 1);
        iter_gs = 0;
        for k = 1:maxit
            y_old = y_gs;
            % 第一行
            y_gs(1) = (b(1) - du(1) * y_gs(2)) / d(1);
            % 中间行
            for i = 2:n-2
                y_gs(i) = (b(i) - dl(i) * y_gs(i-1) - du(i) * y_gs(i+1)) / d(i);
            end
            % 最后一行
            y_gs(end) = (b(end) - dl(end) * y_gs(end-1)) / d(end);
            iter_gs = k;
            if norm(y_gs - y_old, inf) < tol
                break;
            end
        end
        err_gs = norm(y_gs - y_true, inf);
        
        % ----- SOR 迭代 -----
        y_sor = zeros(n-1, 1);
        iter_sor = 0;
        for k = 1:maxit
            y_old = y_sor;
            % 第一行
            y_sor(1) = (1-omega)*y_sor(1) + omega*(b(1) - du(1) * y_sor(2)) / d(1);
            % 中间行
            for i = 2:n-2
                y_sor(i) = (1-omega)*y_sor(i) + omega*(b(i) - dl(i) * y_sor(i-1) - du(i) * y_sor(i+1)) / d(i);
            end
            % 最后一行
            y_sor(end) = (1-omega)*y_sor(end) + omega*(b(end) - dl(end) * y_sor(end-1)) / d(end);
            iter_sor = k;
            if norm(y_sor - y_old, inf) < tol
                break;
            end
        end
        err_sor = norm(y_sor - y_true, inf);
        
        % 输出结果
        fprintf('n = %d, h = %.5f\n', n, h);
        fprintf('Jacobi      : 迭代次数 = %6d, 误差 = %.8e\n', iter_jac, err_jac);
        fprintf('Gauss-Seidel: 迭代次数 = %6d, 误差 = %.8e\n', iter_gs, err_gs);
        fprintf('SOR (ω=%.2f): 迭代次数 = %6d, 误差 = %.8e\n', omega, iter_sor, err_sor);
        fprintf('----------------------------------------\n');
    end
end
