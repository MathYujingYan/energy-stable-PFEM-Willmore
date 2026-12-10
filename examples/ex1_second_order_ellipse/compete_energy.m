function  energy_sum= compete_energy(N,current_X,k0,lambda)
%(k^2)/4 h
    energy_sum=0;
    h = zeros(N, 1);
    h(1)=norm(current_X(1,:)-current_X(N,:));

    for j = 1:N-1
        next_j=mod(j,N)+1;
        X1=current_X(j,:);
        X2=current_X(next_j,:);
        temp = X2 - X1;
        h(j+1) = norm(temp);
    end
    
   
    for j = 2:N
        energy_sum =energy_sum+ h(j)/4 * (k0(j)^2+k0(j-1)^2  ) +lambda*h(j);
    end
        energy_sum=energy_sum+ h(1)/4 * (k0(1)^2+k0(N)^2  ) +lambda*h(1);

end