% 第五章上机题1：幂法

tol = 1e-5;
maxIter = 10000;

A = [ 5, -4,  1;
     -4,  6, -4;
      1, -4,  7];

B = [ 25, -41,  10,  -6;
     -41,  68, -17,  10;
      10, -17,   5,  -3;
      -6,  10,  -3,   2];

[lamda_1_A, x_1_A, k_A] = power_method(A, tol, maxIter);
[lamda_1_B, x_1_B, k_B] = power_method(B, tol, maxIter);

fprintf('幂法参数: tol=%.1e, maxIter=%d\n\n', tol, maxIter);

fprintf('矩阵 A:\n');
fprintf('  lamda_1 = %.10f\n', lamda_1_A);
fprintf('  x_1 =\n');
disp(x_1_A);
fprintf('  迭代次数 k = %d\n\n', k_A);

fprintf('矩阵 B:\n');
fprintf('  lamda_1 = %.10f\n', lamda_1_B);
fprintf('  x_1 =\n');
disp(x_1_B);
fprintf('  迭代次数 k = %d\n', k_B);

function [lamda_1, x_1, k] = power_method(M, tol, maxIter)
n = size(M, 1);
u = rand(n, 1);

lambda_old = inf;
for k = 1:maxIter
    v = M * u;
    [~, l] = max(abs(u));
    lambda = v(l) / u(l);
    u = v / norm(v, inf);
    if abs(lambda - lambda_old) < tol
        break;
    end
    lambda_old = lambda;
end

lamda_1 = lambda;
x_1 = u;
end
