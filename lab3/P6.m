% 第三章上机题6：Hilbert矩阵与Cholesky分解

% Cholesky分解
function A = myCholesky(A)
    n = size(A,1);
    for j = 1:n
        % 计算对角元
        sum = 0;
        for k = 1:j-1
            sum = sum + A(j,k)^2;
        end
        A(j,j) = sqrt(A(j,j) - sum);
        if imag(A(j,j)) ~= 0 || A(j,j) <= 1e-12
            error('矩阵不正定，Cholesky分解失败');
        end
        % 计算该列非对角元
        for i=j+1:n
            sum = 0;
            for k=1:j-1
                sum = sum + A(i,k) * A(j,k);
            end
            A(i,j) = (A(i,j) - sum) / A(j,j);
        end
    end
    % 上三角置零
    for i = 1:n
        for j = i+1:n
            A(i,j) = 0;
        end
    end
end

% 前代法解下三角方程组
function y = forwardSub(L, b)
    n = size(L,1);
    y = zeros(n,1);
    for i = 1:n
        y(i) = (b(i) - L(i,1:i-1)*y(1:i-1)) / L(i,i);
    end
end

% 回代法解上三角方程组
function x = backSub(U, y)
    n = size(U,1);
    x = zeros(n,1);
    for i = n:-1:1
        x(i) = (y(i) - U(i,i+1:n)*x(i+1:n)) / U(i,i);
    end
end

% Cholesky求解 Ax = b
function x = choleskySolve(A, b)
    L = myCholesky(A);     % A = L*L'
    y = forwardSub(L, b);  % L y = b
    x = backSub(L', y);    % L'x = y
end

% 实验函数
function [r_norm, err_norm] = test_hilbert(n, perturb_scale)
    H = hilb(n);
    x_true = ones(n,1);
    b = H * x_true;

    if perturb_scale > 0
        rng(0);
        delta = randn(n,1);
        scale = perturb_scale * norm(b,inf) / norm(delta,inf);
        delta = delta * scale;
        b = b + delta;
    end

    x_hat = choleskySolve(H,b);
    r = b - H * x_hat;
    err = x_hat - x_true;
    r_norm = norm(r,inf);
    err_norm = norm(err,inf);
end


% 实验
fprintf('\n==========（1）==========\n');
[r, err] = test_hilbert(10,0);
fprintf('||r||_inf = %.6e,  ||Δx||_inf = %.6e\n', r, err);


fprintf('\n==========（2）==========\n');
[r, err] = test_hilbert(10,1e-7);
fprintf('||r||_inf = %.6e,  ||Δx||_inf = %.6e\n', r, err);


fprintf('\n==========（3）==========\n');
for n = [8, 12, 14]
    try
        [r, err] = test_hilbert(n,0);
        fprintf('n = %2d: ||r||_inf = %.6e,  ||Δx||_inf = %.6e\n', n, r, err);
    catch ME
        fprintf('n = %2d: %s\n', n, ME.message);
    end
end