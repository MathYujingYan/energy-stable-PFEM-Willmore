function [N_list,dt_list,err,EOC] = manifold_cauchy_study_ZEC(shape,T,lambda,N0,dt0,levels)
N_list=N0*2.^(0:levels-1); dt_list=dt0./2.^(0:levels-1); X=cell(levels,1);
for l=1:levels
    H=run_PC_CN_curve_complete(T,N_list(l),dt_list(l),lambda,shape,false); X{l}=H.Xfinal;
end
err=nan(levels,1); EOC=nan(levels,1);
for l=1:levels-1, err(l)=manifold_distance_ZEC(X{l},X{l+1}); end
for l=2:levels-1, EOC(l)=log(err(l-1)/err(l))/log(2); end
end
