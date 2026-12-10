function A = assemble_dphi_dphi(N,current_X)
% (dphi_j dphi_i)
    A = sparse(N, N);
    h = zeros(N, 1);
    h(1)= norm(current_X(1, :) - current_X(N, :));
    for j = 1:N-1
        next_j = mod(j, N) + 1;
        h(j+1) = norm(current_X(next_j,:) - current_X(j,:));
    end

   for j=2:N-1
      A(j, j) = 1/h(j) + 1/h(j+1) ;
   end  
   A(1,1)= 1/h(1) + 1/h(2) ;
   A(N,N)= 1/h(N) + 1/h(1) ;
    
    for j = 1:N-1
        A(j+1,j) = -1/h(j+1);   
    end
    
    for j=2:N
        A(j-1, j) = -1/h(j) ; 
    end
    
    A(1,N)= -1/h(1)  ;
    A(N,1)= -1/h(1);