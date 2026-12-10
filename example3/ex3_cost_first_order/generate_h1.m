function [h,tau] = generate_h1(N,Xa,Xmetric)

h = zeros(N,1); tau = zeros(N,2);

h(1) = norm(Xmetric(1,:)-Xmetric(N,:));
if h(1) <= 0, error('Degenerate reference edge.'); end
tau(1,:) = (Xa(1,:)-Xa(N,:))/h(1);

for j = 2:N
    h(j) = norm(Xmetric(j,:)-Xmetric(j-1,:));
    if h(j) <= 0, error('Degenerate reference edge at j=%d.',j); end
    tau(j,:) = (Xa(j,:)-Xa(j-1,:))/h(j);
end

end