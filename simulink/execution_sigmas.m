function [along, across] = execution_sigmas(size_dv, execution)
if size_dv < execution(4)
    along = execution(3);
    across = execution(3);
else
    along = execution(1) * size_dv;
    across = execution(2) * size_dv;
end
end
