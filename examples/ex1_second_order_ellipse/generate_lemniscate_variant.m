function X0 =generate_lemniscate_variant(N)

X0=zeros(N,2);

M = 5001; % 精细网格点数
% 1. 生成精细 rho 网格（一个完整周期，包含 rho=1）
rho_fine = linspace(0, 1, M)'; % 列向量

% 2. 计算 a(rho)
a = ones(size(rho_fine)) * 2;
a(rho_fine >= 0.25 & rho_fine <= 0.75) = 1;

% 3. 计算坐标
theta = 2*pi*rho_fine;
cosT = cos(theta);
sinT = sin(theta);
denom = 1 + sinT.^2;
x_fine = (a .* cosT) ./ denom;
y_fine = (a .* cosT .* sinT) ./ denom;

% 4. 计算导数模长 ds/drho
dx_drho = gradient(x_fine, rho_fine);
dy_drho = gradient(y_fine, rho_fine);
ds_drho = sqrt(dx_drho.^2 + dy_drho.^2);

% 5. 数值积分得到 s(rho)
s_fine = cumtrapz(rho_fine, ds_drho);
L = s_fine(end); % 总弧长

% 6. 目标弧长点
s_target = linspace(0, L, N+1)'; s_target = s_target(1:end-1); % N 个点，从 0 到 L - L/N

% 7. 反插得到 rho_target
rho_target = interp1(s_fine, rho_fine, s_target, 'pchip');

% 8. 计算等弧长点坐标
a_target = 2 * ones(size(rho_target));
a_target(rho_target >= 0.25 & rho_target <= 0.75) = 1;
theta_target = 2*pi*rho_target;
cosTt = cos(theta_target);
sinTt = sin(theta_target);
denomt = 1 + sinTt.^2;
x_eq = (a_target .* cosTt) ./ denomt;
y_eq = (a_target .* cosTt .* sinTt) ./ denomt;

X0(:,1)=x_eq;
X0(:,2)=y_eq;
