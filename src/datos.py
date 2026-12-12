import csv

# Lee los datos y omite las celdas vacias

def leer_datos(nombre):
    datos = {}
    with open('data/' + nombre, newline='') as archivo:
        filas = csv.reader(archivo)
        next(filas)
        for t, valor in filas:
            if valor != '':
                datos[int(t)] = float(valor)
    return datos


def guardar_tabla(nombre, encabezado, filas):
    with open('results/' + nombre, 'w', newline='') as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezado)
        escritor.writerows(filas)
