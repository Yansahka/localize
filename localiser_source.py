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
import matplotlib.pyplot as plt
import numpy as np


def localiser_source(Xa, Ya, Xb, Yb, Xc, Yc, Ta, Tb, Tc, V):
    Dab = ((Xb**2 - Xa**2) + (Yb**2 - Ya**2) - (Tb**2 - Ta**2) * V**2) / 2
    Dac = ((Xc**2 - Xa**2) + (Yc**2 - Ya**2) - (Tc**2 - Ta**2) * V**2) / 2

    delta = (Xb - Xa) * (Yc - Ya) - (Xc - Xa) * (Yb - Ya)

    if abs(delta) < 1e-9:
        raise ValueError("Les balises sont alignées")

    Xs = (Dab * (Yc - Ya) - Dac * (Yb - Ya)) / delta
    Ys = ((Xb - Xa) * Dac - (Xc - Xa) * Dab) / delta

    return Xs, Ys


def afficher_scene(Xa, Ya, Xb, Yb, Xc, Yc, Ta, Tb, Tc, V):
    # Calcul de la position source
    Xs, Ys = localiser_source(Xa, Ya, Xb, Yb, Xc, Yc, Ta, Tb, Tc, V)

    print(f"Source: \nXs: {Xs} \nYs: {Ys}")

    # Rayons des cercles
    Ra = Ta * V
    Rb = Tb * V
    Rc = Tc * V

    print(f"\nda : {Ra}\ndb : {Rb}\ndc : {Rc}")

    # Création des cercles
    theta = np.linspace(0, 2 * np.pi, 400)
    circle_A = (Xa + Ra * np.cos(theta), Ya + Ra * np.sin(theta))
    circle_B = (Xb + Rb * np.cos(theta), Yb + Rb * np.sin(theta))
    circle_C = (Xc + Rc * np.cos(theta), Yc + Rc * np.sin(theta))

    # Plot
    plt.figure(figsize=(8, 8))

    # Cercles
    plt.plot(*circle_A, '--', label="Cercle A")
    plt.plot(*circle_B, '--', label="Cercle B")
    plt.plot(*circle_C, '--', label="Cercle C")

    # Balises
    plt.scatter([Xa, Xb, Xc], [Ya, Yb, Yc], marker='^', s=120)
    plt.text(Xa, Ya, " A", fontsize=12)
    plt.text(Xb, Yb, " B", fontsize=12)
    plt.text(Xc, Yc, " C", fontsize=12)

    # Source
    plt.scatter(Xs, Ys, color='red', s=150, label="Source S")
    plt.text(Xs, Ys, " S", fontsize=12, color='red')

    # Mise en forme
    plt.xlabel("X")
    plt.ylabel("Y")
    plt.title("Visualisation de la trilatération")
    plt.axis("equal")
    plt.grid(True)
    plt.legend()
    plt.show()


# =======================
# Exemple de test
# =======================

Xa, Ya = 0, 0
Xb, Yb = 10, 0
Xc, Yc = 0, 10

Ta, Tb, Tc = 5.000, 8.062, 6.708
V = 1

afficher_scene(Xa, Ya, Xb, Yb, Xc, Yc, Ta, Tb, Tc, V)