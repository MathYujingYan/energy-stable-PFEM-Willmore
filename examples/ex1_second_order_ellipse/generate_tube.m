function X0 =generate_tube(N)
% 生成 8x1 跑道形曲线（两条直线 + 两个半圆）的离散点
X0=zeros(N,2);

% 参数设置
r = 0.5;          % 半圆半径
L = 7.0;          % 直线段长度 (总长 8 = 2r + L = 1 + 7)

% 计算总弧长
total_length = 2*pi*r + 2*L;

% 生成弧长参数（均匀分布）
s = linspace(0, total_length, N+1)';
s = s(1:end-1);  % 去掉重复的端点

X = zeros(N, 1);
Y = zeros(N, 1);

% 分段计算坐标
for i = 1:N
    s_i = s(i);
    
    if s_i < pi*r  % 右半圆 (从下到上)
        theta = s_i/r - pi/2;
        X(i) = r * cos(theta) + L/2;
        Y(i) = r * sin(theta);
        
    elseif s_i < pi*r + L  % 上直线 (从右到左)
        X(i) = L/2 - (s_i - pi*r);
        Y(i) = r;
        
    elseif s_i < pi*r + L + pi*r  % 左半圆 (从上到下)
        theta = (s_i - (pi*r + L))/r + pi/2;
        X(i) = r * cos(theta) - L/2;
        Y(i) = r * sin(theta);
        
    else  % 下直线 (从左到右)
        X(i) = -L/2 + (s_i - (pi*r + L + pi*r));
        Y(i) = -r;
    end
end


X0(:,1)=X;
X0(:,2)=Y;
