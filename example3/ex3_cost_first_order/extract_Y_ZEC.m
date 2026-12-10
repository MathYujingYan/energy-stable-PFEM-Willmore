function [X,k,V,kg] = extract_Y_ZEC(N,Y)
% Extract [X_1,X_2,V,varkappa,kappa] from a 5N-vector.
X=zeros(N,2);
X(:,1)=Y(1:N);
X(:,2)=Y(N+1:2*N);
V=Y(2*N+1:3*N);
k=Y(3*N+1:4*N);
kg=Y(4*N+1:5*N);
end
