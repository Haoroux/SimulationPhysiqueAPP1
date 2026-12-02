import numpy as np
import math as m
import matplotlib.pyplot as plt
 
 
#EPREUVE
distance = 15.0 #distance entre le début et la fin
hauteur_d = 5.75-0.9 #hauteur du départ
hauteur_f = hauteur_d-2.75 #hauteur finale
delta_h = hauteur_d-hauteur_f #dénivelé corde
distancePP = m.sqrt(delta_h**2 + distance**2) # distance entre P1 et P2
l_corde = 15.5 #longueur totale corde
alpha = -1*m.atan(delta_h/distance) #angle entre l'horizontale et l'axe u
rayon_roue = 0.064
 
#ELLIPSE
a = l_corde/2 # demi-axe selon u
b = m.sqrt(l_corde**2 - distancePP**2)/2 # demi-axe selon v
 
#REALITE
g = 9.81 #constante de gravité
masse = 1.95 #masse du téléphérique en kg
coef_frottement = 1
 
 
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
d_ett = np.empty(len(d_t))
d_dist_per_screw_rotation = np.empty(33)
d_rendement = np.empty(len(d_t))
cheminees = np.arange(2.5, 14.5, 2)
 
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

def calcul_e(y,s_1):
    new_ep = masse*g*y
    new_ec = 0.5*masse*s_1**2
    return new_ep,new_ec

#Calcul la distance parcourue par rotation de roues, et donc la distance par rotation de la pale
def calcul_dist_pale(r_roues,lst):
    dist = 0
    for i in range(len(lst)):
        dist += 2*m.pi*r_roues
        lst[i] = dist
    return lst

#Calcul l’arrivé des cadeau vis à vis d’une cheminee pour chaque pale, renvoie l’endroit d’arrivée et la distance entre la cheminée et le cadeau
def calcul_largage(dist_to_check,cheminee):
    d_s_1_to_check = []
    d_x_to_check = []
    d_y_to_check = []
    d_v_1_to_check = []

    res = []
    res_x = []

    for i in dist_to_check:
        indice_to_check = find_point(i,d_s)
        d_s_1_to_check.append(d_s_1[indice_to_check])
        d_x_to_check.append(d_x[indice_to_check])
        d_y_to_check.append(d_y[indice_to_check])
        d_v_1_to_check.append(d_v_1[indice_to_check])


    for i in range(len(d_s_1_to_check)):
        x, y, s_1, v_1 = d_x_to_check[i], d_y_to_check[i], d_s_1_to_check[i], d_v_1_to_check[i]
        beta = alpha+m.atan(v_1)
        vx = m.cos(beta)*s_1
        vy = m.sin(beta)*s_1
        if vx <= 0:
            res.append(np.nan); 
            continue
        t = (cheminee - x) / vx
        if t <= 0:                          
            res.append(np.nan); 
            continue
        res.append(y+vy*t-(1/2)*g*t**2)
        res_x.append(x + vx*(vy + m.sqrt(vy**2 + 2*g*y))/g)
    return res,res_x

#Cherche le résultat dans une liste qui est le plus proche d’une valeur donnée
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
d_ett[0] = ep+ec
d_rendement[0] = np.nan

#tf
n_valide = len(d_t)
for i in range(1, len(d_t)):
    #Vérifie si on reste dans le lieu de l’ellipse
    if abs(d_u[i-1] + d_u_1[i-1]*step) >= 0.999*a:#Pour éviter les artefacts et calcul impossible
        n_valide = i
        break
 
    u,u_1,u_2 = calcul_u(d_u[i-1], d_u_1[i-1], d_u_2[i-1])
    v,v_1,v_2 = calcul_v(u)
    x,y = uv_to_xy(u,v)
    s,s_1,s_2 = calcul_s(d_s[i-1], d_s_1[i-1], u_1,u_2,v_1,v_2)
    ep,ec = calcul_e(y,s_1)
    d_u[i], d_u_1[i], d_u_2[i] = u, u_1, u_2
    d_v[i], d_v_1[i] = v, v_1
    d_x[i], d_y[i] = x, y
    d_s[i], d_s_1[i], d_s_2[i] = s, s_1, s_2
    d_ep[i],d_ec[i] = ep,ec
    d_ett[i] = ep+ec
    den_rendement = d_ep[i]-d_ep[i-1]
    if den_rendement<0:
        d_rendement[i] = -(d_ec[i] - d_ec[i-1])/den_rendement
    else:
        d_rendement[i] = np.nan
 
# on enlève les emplacement de trop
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
d_ett = d_ett[:n_valide]
d_rendement = d_rendement[:n_valide]
best_screw_step = []
s_largage_dist = []
x_arrivee = []

#Utilise trois fonctions plus haut pour déterminer la pale idéal de largage
def ideal_largage():
    dist_to_possibly_check = calcul_dist_pale(rayon_roue,d_dist_per_screw_rotation)
    for i in cheminees:
        results,results_x = calcul_largage(dist_to_possibly_check,i)
        best_step = find_point(0,results)
        best_screw_step.append(best_step+1)
        s_largage_dist.append(dist_to_possibly_check[best_step])
        x_arrivee.append(results_x[best_step])
        


ideal_largage()

#GRAPHES
#Ne sers juste à afficher les cheminées et les moments de largages ainsi que d’arrivé des cadeaux
idx_chem = [find_point(xc, d_x) for xc in cheminees]
t_chem = [d_t[i] for i in idx_chem]
s_chem = [d_s[i] for i in idx_chem]

largage_points_indice = [find_point(s, d_s) for s in s_largage_dist]
largage_points_t = [d_t[i] for i in largage_points_indice]
largage_points_s = [d_s[i] for i in largage_points_indice]
largage_points_x = [d_x[i] for i in largage_points_indice]
largage_points_y = [d_y[i] for i in largage_points_indice]



print(best_screw_step)

#FENETRE TRAJ,VIT,DIST,ACC
plt.figure(figsize=(12,5))
 
#trajectoire et cheminées
plt.subplot(2,2,1)
plt.plot(d_x,d_y,label="trajectoire")
plt.scatter(cheminees,np.zeros(len(cheminees)), 50, color = "red",label="cheminées")
plt.scatter(largage_points_x,largage_points_y, 50, color = "green",label="largage")
plt.scatter(x_arrivee,np.zeros(len(x_arrivee)), 50, color="black", marker="x",linewidths=2, zorder=4, label="arrivée largage")

plt.legend()
plt.title("Trajectoire et autres informations")
plt.xlabel("distance(m)")
plt.ylabel("hauteur(m)")
 
# 2) Distance parcourue
plt.subplot(2, 2, 2)
plt.plot(d_t, d_s,label = "dist. parc. le long de la courbe",color = "blue")


plt.scatter(t_chem,s_chem, 50, color = "red",label="cheminées",zorder=3)
plt.scatter(largage_points_t,largage_points_s, 50, color = "green",label="largage",zorder=3)

plt.legend()
plt.title("Distance parcourue")
plt.xlabel("t (s)")
plt.ylabel("s (m)")
 
# 3) Vitesse
plt.subplot(2, 2, 3)
plt.plot(d_t, d_s_1, color = "blue")

plt.title("Vitesse")
plt.xlabel("t (s)")
plt.ylabel("s' (m/s)")
 
# 4) Accélération
plt.subplot(2, 2, 4)
plt.plot(d_t, d_u_2, color = "orange")
plt.plot(d_t, d_s_2, color = "blue")

plt.title("Accélération")
plt.xlabel("t (s)")
plt.ylabel("s'' (m/s²)")
 
plt.tight_layout()

#FENETRE ENERGIE
plt.figure(figsize=(12,5))

plt.subplot(1, 2, 1)
plt.plot(d_t, d_ep, label="E. potentielle")
plt.plot(d_t, d_ec, label="E. cinétique")
plt.plot(d_t, d_ett, label="E. totale")

plt.legend()
plt.title("Énergies")
plt.xlabel("t (s)")
plt.ylabel("E (J)")

plt.subplot(1, 2, 2)
plt.plot(d_t, d_rendement)
plt.ylim(0, 1)
plt.title("Rendement")
plt.xlabel("t (s)")
plt.ylabel("η")

plt.tight_layout()

plt.show()