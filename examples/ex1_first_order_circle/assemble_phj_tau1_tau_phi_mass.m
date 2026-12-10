function M = assemble_phj_tau1_tau_phi_mass(N,current_X1,current_X0)
%(phi_j*tau1-tau2,phi_i)

    M = sparse(N, N);  
    h1 = zeros(N, 1);
    tau1=zeros(N,2);
    
    h1(1)=norm(current_X1(1,:)-current_X1(N,:));
    tau1(1,:)=( current_X1(1,:)-current_X1(N,:) ) / h1(1);
    for j = 1:N-1
        next_j=mod(j,N)+1;
        X11=current_X1(j,:);
        X12=current_X1(next_j,:);
        temp1 = X12 - X11;
        h1(j+1) = norm(temp1);
        tau1(j+1,:)=temp1/h1(j+1);
    end
    
%     h0 = zeros(N, 1);
    tau0=zeros(N,2);
%     h0(1)=norm(current_X0(1,:)-current_X0(N,:));
    tau0(1,:)=( current_X0(1,:)-current_X0(N,:) ) / h1(1);
    for j = 1:N-1
        next_j=mod(j,N)+1;
        X01=current_X0(j,:);
        X02=current_X0(next_j,:);
        temp0 = X02 - X01;
%         h1(j+1) = norm(temp0);
        tau0(j+1,:)=temp0/h1(j+1);
    end
    
%%%%   Ö®Ç°ÊÇh1
    M(N,N)=0.5 * (h1(N)* (tau1(N,1)*(tau1(N,1)-tau0(N,1)) + tau1(N,2) *(tau1(N,2)-tau0(N,2)))   +   h1(1)*  (tau1(1,1)*(tau1(1,1)-tau0(1,1)) + tau1(1,2) *(tau1(1,2)-tau0(1,2)))                                                          );
    for j = 1:N-1
        M(j,j) = 0.5 * (   h1(j)* (tau1(j,1)*(tau1(j,1)-tau0(j,1)) + tau1(j,2) *(tau1(j,2)-tau0(j,2)))  +    h1(j+1)* (tau1(j+1,1)*(tau1(j+1,1)-tau0(j+1,1)) + tau1(j+1,2) *(tau1(j+1,2)-tau0(j+1,2)))   );
    end

end