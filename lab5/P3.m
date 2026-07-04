% 第五章上机题3：QR算法

A = [ 0.5,  0.5,  0.5,  0.5;
      0.5,  0.5, -0.5, -0.5;
      0.5, -0.5,  0.5, -0.5;
      0.5, -0.5, -0.5,  0.5];

tol = 1e-6;
maxIter = 10000;

is_quasi_tri = true;
n = size(A, 1);

for k = 1:maxIter
    [Q, R] = qr(A);
    A = R * Q;
    fprintf('第 %d 轮：\n', k);
    disp(A);

    % 判断是否为拟上三角阵
    is_quasi_tri = true;
    for i = 1:n-1
        % 检查次对角线以下元素是否为零
        if any( abs(A(i+2:end, i)) > tol )
            is_quasi_tri = false;
            break;
        end
        % 检查是否为大于2×2的块
        if abs(A(i+1,i)) > tol
            if i+2 <= n && any( abs(A(i+2:end, i+1)) > tol )
                is_quasi_tri = false;
                break;
            end
        end
    end

    if is_quasi_tri
        break;
    end
end

if is_quasi_tri == false
    fprintf('The algorithm did not converge within %d iterations.\n', maxIter);
else
    fprintf('特征值：\n');
    % 提取对角块特征值
    i = 1;
    while i <= n
        if i == n || abs(A(i+1,i)) < tol
            fprintf('%12.9f\n', A(i,i));
            i = i+1;
        else
            % 2x2块，计算特征值
            a = A(i,i); b = A(i,i+1);
            c = A(i+1,i); d = A(i+1,i+1);
            lambda = eig([a b; c d]);
            fprintf('%12.8f + %12.8fi\n', real(lambda(1)), imag(lambda(1)));
            fprintf('%12.8f + %12.8fi\n', real(lambda(2)), imag(lambda(2)));
            i = i+2;
        end
    end
end
