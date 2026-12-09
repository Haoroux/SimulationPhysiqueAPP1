"""
Ce code est une version adaptée du code V5 pour pouvoir afficher les données extraites du Tracker. 
Le Tracker exportant un fichier .txt, il faut préalablement retirer la première ligne et transformer (en renommant) l'extension du fichier en .csv.
"""

import numpy as np
import math as m
import matplotlib.pyplot as plt
 
 
#EPREUVE
distance = 15.0 #distance entre le début et la fin
hauteur_d = 6.75 #hauteur du départ
hauteur_f = hauteur_d-2.75 #hauteur finale
delta_h = hauteur_d-hauteur_f #dénivelé corde
distancePP = m.sqrt(delta_h**2 + distance**2) # distance entre P1 et P2
l_corde = 15.5 #longueur totale corde
alpha = -1*m.atan(delta_h/distance) #angle entre l'horizontale et l'axe u
 
#ELLIPSE
a = l_corde/2 # demi-axe selon u
b = m.sqrt(l_corde**2 - distancePP**2)/2 # demi-axe selon v
 
#REALITE
g = 9.81 #constante de gravité
masse = 2 #masse du téléphérique en kg
coef_frottement = 0.2
 
 
#INITIALISATION DES TABLEAUX
step = 0.001 #pas de temps
end = 10   #durée maximale (s)
u = -distancePP/2 #ou -0.9*a
u_1 = 0.0
 
d_t = np.arange(0, end, step)
 
d_u = np.empty(len(d_t))
d_u_1 = np.empty(len(d_t))
d_u_2 = np.empty(len(d_t))
d_v = np.empty(len(d_t))
d_v_1 = np.empty(len(d_t))
d_x = np.empty(len(d_t))
d_y = np.empty(len(d_t))
d_s = np.empty(len(d_t))
d_s_1 = np.empty(len(d_t))
d_s_2 = np.empty(len(d_t))
d_ep = np.empty(len(d_t))
d_ec = np.empty(len(d_t))
d_rendement = np.empty(len(d_t))
 
#Fonctions
 
def uv_to_xy(u,v):
    x = distance/2 + u*m.cos(alpha)-v*m.sin(alpha)
    y = hauteur_d - delta_h/2 + u*m.sin(alpha)+v*m.cos(alpha)
    return (x,y)
 
def calcul_v(u):
    v = -b*(1-u**2/a**2)**(1/2)
    v_1 = (b/(a**2))*(1/(1-(u**2)/(a**2))**(1/2))*u
    v_2 = (b/(a**2))*(1-(u**2)/(a**2))**(-3/2)
    return v,v_1,v_2
 
def calcul_u(last_u,last_u_1,last_u_2):
    new_u = last_u + last_u_1*step
    new_u_1 = last_u_1 + last_u_2*step
    _,new_v_1,new_v_2 = calcul_v(new_u)
    new_u_2 = (-1*(new_v_1*new_v_2*new_u_1**2)/(1+new_v_1**2)-(coef_frottement*new_u_1)/masse-(g*(m.sin(alpha)+new_v_1*m.cos(alpha))/(1+new_v_1**2)))
    return new_u,new_u_1,new_u_2
 
def calcul_s(last_s,last_s_1,u_1,u_2,v_1,v_2):
    new_s = last_s + last_s_1*step
    new_s_1 = u_1*m.sqrt(1+v_1**2)
    new_s_2 = u_2*m.sqrt(1+v_1**2) + u_1**2*v_1*v_2/m.sqrt(1+v_1**2)
    return new_s,new_s_1,new_s_2

def calcul_e(last_ep,last_ec,y,s_1):
    new_ep = masse*g*y
    new_ec = 0.5*masse*s_1**2
    return new_ep,new_ec

def find_point(value,lst):
    '''
    @pre:
        value: valeur du point recherché
        lst: liste dans laquelle rechercher le point
    @post:
        Retourne l'indice de l'élément de lst le plus proche de value
    '''
    indice = 0
    for i in range(len(lst)):
        if abs(lst[i]-value) < abs(lst[indice]-value):
            indice = i
    return indice

#CALCUL DES VALEURS
#t0
v,v_1,v_2 = calcul_v(u)
u_2 = (-1*(v_1*v_2*u_1**2)/(1+v_1**2)-(coef_frottement*u_1)/masse-(g*(m.sin(alpha)+v_1*m.cos(alpha))/(1+v_1**2)))
x,y = uv_to_xy(u,v)
s = 0.0
s_1 = u_1*m.sqrt(1+v_1**2)
s_2 = u_2*m.sqrt(1+v_1**2) + u_1**2*v_1*v_2/m.sqrt(1+v_1**2)
ep = masse*g*y
ec = 0.5*masse*s_1**2

 
d_u[0], d_u_1[0], d_u_2[0] = u, u_1, u_2
d_v[0], d_v_1[0] = v, v_1
d_x[0], d_y[0] = x, y
d_s[0], d_s_1[0], d_s_2[0] = s, s_1, s_2
d_ep[0] = ep
d_ec[0] = ec
d_rendement[0] = np.nan

#tf
n_valide = len(d_t)
for i in range(1, len(d_t)):
    #Vérifie si on reste dans le lieu de l’ellipse
    if abs(d_u[i-1] + d_u_1[i-1]*step) >= a:
        n_valide = i
        break
 
    u,u_1,u_2 = calcul_u(d_u[i-1], d_u_1[i-1], d_u_2[i-1])
    v,v_1,v_2 = calcul_v(u)
    x,y = uv_to_xy(u,v)
    s,s_1,s_2 = calcul_s(d_s[i-1], d_s_1[i-1], u_1,u_2,v_1,v_2)
    ep,ec = calcul_e(ep,ec,y,s_1)
    d_u[i], d_u_1[i], d_u_2[i] = u, u_1, u_2
    d_v[i], d_v_1[i] = v, v_1
    d_x[i], d_y[i] = x, y
    d_s[i], d_s_1[i], d_s_2[i] = s, s_1, s_2
    d_ep[i],d_ec[i] = ep,ec
    den_rendement = d_ep[i]-d_ep[i-1]
    if den_rendement<0:
        d_rendement[i] = -(d_ec[i] - d_ec[i-1])/den_rendement
    else:
        d_rendement[i] = np.nan
 
# cleaning des tableaux
d_t = d_t[:n_valide]
d_u = d_u[:n_valide]
d_u_1 = d_u_1[:n_valide]
d_u_2 = d_u_2[:n_valide]
d_v = d_v[:n_valide]
d_v_1 = d_v_1[:n_valide]
d_x = d_x[:n_valide]
d_y = d_y[:n_valide]
d_s = d_s[:n_valide]
d_s_1 = d_s_1[:n_valide]
d_s_2 = d_s_2[:n_valide]
d_ep = d_ep[:n_valide]
d_ec = d_ec[:n_valide]
d_rendement = d_rendement[:n_valide]


#GRAPHES
cheminees = np.arange(2.5, 14.5, 2)
idx_chem = [find_point(xc, d_x) for xc in cheminees]
t_chem = [d_t[i] for i in idx_chem]
s_chem = [d_s[i] for i in idx_chem]

# Chargement des données externes (remplacez "donnees.csv" par votre fichier)
data_ext = np.loadtxt("essai5.csv", delimiter=",", skiprows=1)
x_ext = data_ext[:, 1] * 1
y_ext = data_ext[:, 2] + 10

x_ext = np.flip(x_ext, 0)

# x_ext = data_ext[:, 0]

#FENETRE TRAJ,VIT,DIST,ACC
plt.figure(figsize=(12,5))
 
#trajectoire, cheminées et nuage de points
plt.plot(d_x, d_y, label="trajectoire")
plt.scatter(cheminees, np.zeros(len(cheminees)), s=50, color="red", label="cheminées")
plt.scatter(x_ext, y_ext, s=20, color="green", alpha=0.7, label="données externes")

plt.legend()
plt.title("Trajectoire et autres informations")
plt.xlabel("distance [m]")
plt.ylabel("hauteur [m]")

plt.show()