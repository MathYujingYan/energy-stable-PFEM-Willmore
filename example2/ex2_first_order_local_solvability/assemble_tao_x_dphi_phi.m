function M = assemble_tao_x_dphi_phi(N,current_X,X0)

    M = sparse(N, N);  
    h = zeros(N, 1);
    tau=zeros(N,2);
    
    h(1)=norm(current_X(1,:)-current_X(N,:));
    tau(1,:)=( current_X(1,:)-current_X(N,:) ) / h(1);
    for j = 1:N-1
        next_j=mod(j,N)+1;
        X1=current_X(j,:);
        X2=current_X(next_j,:);
        temp = X2 - X1;
        h(j+1) = norm(temp);
        tau(j+1,:)=temp/h(j+1);
    end
    xx=current_X-X0;
  
    M(N,N)= 0.5*( dot(tau(N,:),xx(N,:)) - dot(tau(1,:),xx(N,:)) );
    for j = 1:N-1
        M(j,j) = 0.5*( dot(tau(j,:),xx(j,:)) - dot(tau(j+1,:),xx(j,:))  );
    end
    
    for j = 1:N-1
        M(j+1,j) = - 0.5 * dot(tau(j+1,:),xx(j+1,:))  ;
    end
    
    for j=2:N
        M(j-1, j) = 0.5* dot(tau(j,:),xx(j-1,:) ) ;
    end
    
    M(1,N)= - 0.5 * dot(tau(1,:),xx(1,:)) ;
    M(N,1)=  0.5 * dot(tau(1,:),xx(N,:))  ;
    

end