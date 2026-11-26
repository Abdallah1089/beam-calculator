P=float(input("Point load P (kN): "))
a=float(input("Distance of the point load from A (m): "))
w=float(input("UDL(kN/m): "))
L=float(input("beam length(m): "))

udl_force=w*L
R_B=(P*a+udl_force*L/2)/L
R_A=P+udl_force-R_B

print("R_A=",R_A,"kN","R_B=",R_B,"kN")
