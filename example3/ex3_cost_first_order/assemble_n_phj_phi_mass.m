function M = assemble_n_phj_phi_mass(N,current_X,n_index)
%(phi_j*n1,phi_i)
    M = sparse(N, N);  
    h = zeros(N, 1);
    n = zeros(N,2);
    h(1)=norm(current_X(1,:)-current_X(N,:));
    hj_chuizhi1=[current_X(1,2)-current_X(N,2),-current_X(1,1)+current_X(N,1)]; %（b,-a）
    n(1,:)=-hj_chuizhi1/h(1);
    for j = 1:N-1
        next_j=mod(j,N)+1;
        X1=current_X(j,:);
        X2=current_X(next_j,:);
        temp = X2 - X1;
        h(j+1) = norm(temp);
        a = temp(1,1);
        b = temp(1,2);
        hj_chuizhi=[b,-a];
        n(j+1,:)=-hj_chuizhi/h(j+1);
    end
    
    M(N,N)=0.5 * (h(N)*n(N,n_index)+ h(1)*n(1,n_index));
    for j = 1:N-1
        M(j,j) = 0.5 * (h(j)*n(j,n_index)+h(j+1)*n(j+1,n_index));
    end

end