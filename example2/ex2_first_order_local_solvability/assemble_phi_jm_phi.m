function M = assemble_phi_jm_phi(N,current_X,X0)
% function M = assemble_phi_jm_phi(N,X0,current_X)
    M = sparse(N, N);  
    h = zeros(N, 1);
    j_m=zeros(N,1);
   
    h(1)=norm(current_X(1,:)-current_X(N,:));
    for j = 1:N-1
        next_j=mod(j,N)+1;
        X1=current_X(j,:);
        X2=current_X(next_j,:);
        temp = X2 - X1;
        h(j+1) = norm(temp);
    end
 
    for j=1:N-1
       j_m(j+1)=sqrt( norm(X0(j+1,:)-X0(j,:)) / norm(current_X(j+1,:)-current_X(j,:))) ;
    end
    j_m(1) =sqrt( norm(X0(1,:)-X0(N,:)) / norm(current_X(1,:)-current_X(N,:))) ;
    
    M(N,N)=0.5 * ( j_m(1)* h(1) +  j_m(N)* h(N) );
    for j = 1:N-1
        M(j,j) = 0.5 * ( j_m(j)* h(j) +  j_m(j+1)* h(j+1) );
    end

end