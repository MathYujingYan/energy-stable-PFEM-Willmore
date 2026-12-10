function [Xtilde,ktilde,Vtilde,kgtilde,Qtilde] = predictor_ZEC_half(dt,N,Xm,km,Qm,Uold,lambda)
[Xtilde,ktilde,Vtilde,kgtilde,Qtilde] = ...
    first_order_step_U(dt/2,N,Xm,km,Qm,Uold,lambda);
end
