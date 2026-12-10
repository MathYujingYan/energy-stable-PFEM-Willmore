function modifiedEnergy=wf2_modified_energy(energy,Q)
% The same definition for FIRST and SECOND order, at every saved time level.
assert(isequal(size(energy),size(Q)),'WF2:EnergySize','Energy and Q must have matching sizes.');
modifiedEnergy = energy + 0.5*(Q.^2 - 1);
end
