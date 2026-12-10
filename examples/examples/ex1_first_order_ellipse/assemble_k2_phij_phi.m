function M = assemble_k2_phij_phi(N,current_X,k)
%(k^2 phi_j ,phi_i)
    M = sparse(N, N);  
    h = zeros(N, 1);
   
    h(1)=norm(current_X(1,:)-current_X(N,:));
    for j = 1:N-1
        next_j=mod(j,N)+1;
        X1=current_X(j,:);
        X2=current_X(next_j,:);
        temp = X2 - X1;
        h(j+1) = norm(temp);
    end
    
    
    M(N,N)=0.5 * k(N)^2* ( h(N)+ h(1) );
    for j = 1:N-1
        M(j,j) = 0.5 *k(j)^2 *( h(j) + h(j+1) );
    end

end