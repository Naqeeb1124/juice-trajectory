function o = force_model()
reflectivity = 1.3;
area = 85;
mass = 5956;
o = [reflectivity * area / mass 1 1 1];
end
