"""
Identification de la source d'un signal grace a trois balises identifie par leur coordonnees respectifs dans le plan
Apres analyse on a ce systeme d'equation:
 |Xs^2 - Ys^2 - 2XsXa - 2YsYa = (TaV)^2 - Xa^2-Ya^2
<|Xs^2 - Ys^2 - 2XsXb - 2YsYb = (TbV)^2 - Xb^2-Yb^2
 |Xs^2 - Ys^2 - 2XsXc - 2YsYc = (TcV)^2 - Xc^2-Yc^2
Il s'agit d'un systeme qui apparait en Trilateration

 Ou:
- (Xs, Ys) sont les coordonnees de la source dont on cherche a identifier la position
- (Xa, Ya), (Xb, Yb) et (Xc, Yc) sont les coordonnees des balises
- Ta, Tb, et Tc le temps pour que le signal arrive recpectivement sur les balises A, B et C
- V la vitesse constante du signal

NB: Les balises ne doivent pas etre alignees.
"""
import numpy as np
from scipy.optimize import least_squares
import matplotlib.pyplot as plt

# Coordonnées des balises
A = np.array([0, 0])
B = np.array([10, 0])
C = np.array([0, 10])

# Distances mesurées
da = 5.0
db = 8.062
dc = 6.708

# Fonction d'erreur
def erreur(pos):
    x, y = pos
    return [
        np.linalg.norm([x - A[0], y - A[1]]) - da,
        np.linalg.norm([x - B[0], y - B[1]]) - db,
        np.linalg.norm([x - C[0], y - C[1]]) - dc
    ]

# Estimation initiale
initial_guess = [2, 2]

# Résolution
result = least_squares(erreur, initial_guess)
xs, ys = result.x

print(f"Position estimée de la source : ({xs:.2f}, {ys:.2f})")

theta = np.linspace(0, 2*np.pi, 200)

plt.figure(figsize=(6,6))

# Cercles
plt.plot(A[0] + da*np.cos(theta), A[1] + da*np.sin(theta))
plt.plot(B[0] + db*np.cos(theta), B[1] + db*np.sin(theta))
plt.plot(C[0] + dc*np.cos(theta), C[1] + dc*np.sin(theta))

# Balises
plt.scatter(*A)
plt.scatter(*B)
plt.scatter(*C)

# Source estimée
plt.scatter(xs, ys)

plt.axis('equal')
plt.grid()
plt.title("Localisation de la source par trilatération")
plt.show()
