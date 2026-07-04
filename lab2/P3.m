% 第二章上机题3：J0(x)的零点

% 定义函数
f = @(x) besselj(0, x);

% 存储零点
roots = zeros(1, 10);

% 寻找前10个正零点
count = 0;
x = 0;
step = 0.5;

while count < 10
    a = x;
    b = x + step;

    if f(a) * f(b) < 0   % 出现变号 → 有根区间
        count = count + 1;
        roots(count) = fzerotx(f, [a, b]);
        fprintf('第 %2d 个零点: x = %.10f\n', count, roots(count));
    end

    x = x + step;
end

% 输出结果
disp('前10个正零点为：');
disp(roots);

% 绘图
x_plot = linspace(0, 35, 1000);
y_plot = besselj(0, x_plot);

figure;
plot(x_plot, y_plot, 'b-', 'LineWidth', 1.5);
hold on;
grid on;

% 标出零点
plot(roots, zeros(size(roots)), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);

title('J_0(x)及其前10个正零点');
xlabel('x');
ylabel('J_0(x)');
legend('J_0(x)', '零点');