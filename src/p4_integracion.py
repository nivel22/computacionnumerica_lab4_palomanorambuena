import matplotlib.pyplot as plt
from datos import leer_datos, guardar_tabla


# Calcula los aportes de cada bloque en millones de m3

def integrar(Q):
    h = 86400
    trapecio = []
    simpson = []
    simpson38 = []
    nc4 = []
    for i in range(0,12):
        trapecio.append(h/2*(Q[i]+Q[i+1])/1000000)
    for i in range(0,12,2):
        simpson.append(h/3*(Q[i]+4*Q[i+1]+Q[i+2])/1000000)
    for i in range(0,12,3):
        simpson38.append(3*h/8*(Q[i]+3*Q[i+1]+3*Q[i+2]+Q[i+3])/1000000)
    for i in range(0,12,4):
        nc4.append(2*h/45*(7*Q[i]+32*Q[i+1]+12*Q[i+2]+32*Q[i+3]+7*Q[i+4])/1000000)
    return trapecio, simpson, simpson38, nc4


def main():
    Q = leer_datos('caudal_maule.csv')
    bloques = integrar(Q)
    nombres = ['Trapecio','Simpson 1/3','Simpson 3/8','Newton-Cotes n=4']
    filas = []
    totales = []
    for j in range(4):
        paso = j+1
        for i in range(len(bloques[j])):
            fila = [nombres[j], i*paso, (i+1)*paso, f'{bloques[j][i]:.4f}']
            filas.append(fila)
            print(fila)
        totales.append(sum(bloques[j]))
    guardar_tabla('p4_bloques.csv', ['regla','inicio_dias','fin_dias','volumen_Mm3'], filas)
    filas = []
    for i in range(4):
        filas.append([nombres[i],f'{totales[i]:.4f}'])
        print(filas[-1])
    guardar_tabla('p4_volumenes.csv',['regla','volumen_Mm3'],filas)
    base = 268.15*12*86400/1000000
    exceso = totales[1]-base
    print(f'Volumen sin temporal: {base:.4f} Mm3')
    print(f'Exceso: {exceso:.4f} Mm3')
    print(f'Porcentaje de Colbun: {exceso/1544*100:.4f} %')
    plt.bar(nombres,totales)
    plt.ylabel('Volumen (Mm3)')
    plt.xticks(rotation=15)
    plt.tight_layout()
    plt.savefig('results/p4_volumenes.png')
    plt.close()


if __name__ == '__main__':
    main()
