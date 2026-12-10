function EOC = local_eoc(e)

    n = length(e);

    EOC = nan(n,1);

    for i = 2:n

        if e(i-1)>0 && e(i)>0

            EOC(i) = ...
                log(e(i-1)/e(i))/log(2);

        end

    end

end