import numpy as np
from numpy import sin, cos, arctan2
from itertools import cycle
from sys import argv, exit
import pyqtgraph as pg
from pyqtgraph import QtCore, QtWidgets, QtGui


class InvertedPendulum(QtWidgets.QWidget):
    '''Inicjalizacja stałych:
    M - masa wózka
    m - masa kulki
    l - długość ramienia wahadła

    Warunków początkowych:
    x0 - początkowe położenie wózka
    dx0 - początkowa prędkość wózka
    theta0 - początkowe położenie wahadla
    dtheta0 - początkowa prędkość wahadła

    Zakłócenia zewnętrznego:
    dis_cyc - zmienna odpowiada za to, czy zakłócenie jest zapętlone
    disruption - wartości zakłócenia w kolejnych chwilach czasowych

    Parametry planszy/obrazka:
    iw, ih - szerokość i wysokość obrazka
    x_max - maksymalna współrzędna pozioma (oś x jest symetryczna, więc minimalna wynosi -x_max)
    h_min - minialna współrzędna pionowa
    h_max - maksymalna współrzędna pionowa

    Powyższe dane są pobierane z pliku jeśli zmienna f_name nie jest pusta'''

    def __init__(self, M=10, m=5, l=50, x0=0, theta0=0, dx0=0, dtheta0=0, dis_cyc=True, disruption=[0], iw=1000, ih=500,
                 x_max=100, h_min=0, h_max=100, f_name=None):
        if f_name:
            with open(f_name) as f_handle:
                lines = f_handle.readlines()
                init_cond = lines[0].split(' ')
                self.M, self.m, self.l, self.x0, self.theta0, self.dx0, self.dtheta0 = [float(el) for el in
                                                                                        init_cond[:7]]
                self.image_w, self.image_h, self.x_max, self.h_min, self.h_max = [int(el) for el in init_cond[-5:]]
                if lines[1].strip() == '1':
                    self.disruption = cycle([float(el) for el in lines[2].split(' ')])
                else:
                    self.disruption = iter([float(el) for el in lines[2].split(' ')])
        else:
            self.M, self.m, self.l, self.x0, self.theta0, self.dx0, self.dtheta0 = M, m, l, x0, theta0, dx0, dtheta0
            self.image_w, self.image_h, self.x_max, self.h_min, self.h_max = iw, ih, x_max, h_min, h_max
            if dis_cyc:
                self.disruption = cycle(disruption)
            else:
                self.disruption = iter(disruption)
        super(InvertedPendulum, self).__init__(parent=None)

    # Inicjalizacja obrazka
    def init_image(self):
        self.h_scale = self.image_h / (self.h_max - self.h_min)
        self.x_scale = self.image_w / (2 * self.x_max)
        self.hor = (self.h_max - 10) * self.h_scale
        self.c_w = 16 * self.x_scale
        self.c_h = 8 * self.h_scale
        self.r = 8
        self.x = self.x0
        self.theta = self.theta0
        self.dx = self.dx0
        self.dtheta = self.dtheta0
        self.setFixedSize(self.image_w, self.image_h)
        self.show()
        self.setWindowTitle("Inverted Pendulum")
        self.update()

    # Rysowanie wahadła i miarki
    def paintEvent(self, e):
        x, x_max, x_scale, theta = self.x, self.x_max, self.x_scale, self.theta
        hor, l, h_scale = self.hor, self.l, self.h_scale
        image_w, c_w, c_h, r, image_h, h_max, h_min = self.image_w, self.c_w, self.c_h, self.r, self.image_h, self.h_max, self.h_min
        painter = QtGui.QPainter(self)
        painter.setPen(pg.mkPen('k', width=2.0 * self.h_scale))
        painter.drawLine(0, int(hor), int(image_w), int(hor))
        painter.setPen(pg.mkPen((165, 42, 42), width=2.0 * self.x_scale))
        painter.drawLine(int(x_scale * (x + x_max)), int(hor), int(x_scale * (x + x_max - l * sin(theta))),
                         int(hor - h_scale * (l * cos(theta))))
        painter.setPen(pg.mkPen('b'))
        painter.setBrush(pg.mkBrush('b'))
        painter.drawRect(int(x_scale * (x + x_max) - c_w / 2), int(hor - c_h / 2), int(c_w), int(c_h))
        painter.setPen(pg.mkPen('r'))
        painter.setBrush(pg.mkBrush('r'))
        painter.drawEllipse(int(x_scale * (x + x_max - l * sin(theta) - r / 2)),
                            int(hor - h_scale * (l * cos(theta) + r / 2)), int(r * x_scale), int(r * h_scale))
        painter.setPen(pg.mkPen('k'))
        for i in np.arange(-x_max, x_max, x_max / 10):
            painter.drawText(int((i + x_max) * x_scale), int(image_h - 10), str(int(i)))
        for i in np.arange(h_min, h_max, (h_max - h_min) / 10):
            painter.drawText(0, int(image_h - (int(i) - h_min) * h_scale), str(int(i)))

    # Rozwiązanie równań mechaniki wahadła
    def solve_equation(self, F):
        l, m, M = self.l, self.m, self.M
        g = 9.81
        a11 = M + m
        a12 = -m * l * cos(self.theta)
        b1 = F - m * l * self.dtheta ** 2 * sin(self.theta)
        a21 = -cos(self.theta)
        a22 = l
        b2 = g * sin(self.theta)
        a = np.array([[a11, a12], [a21, a22]])
        b = np.array([b1, b2])
        sol = np.linalg.solve(a, b)
        return sol[0], sol[1]

    # Scałkowanie numeryczne przyśpieszenia, żeby uzyskać pozostałe parametry układu
    def count_state_params(self, F, dt=0.002):
        ddx, ddtheta = self.solve_equation(F)
        self.dx += ddx * dt
        self.x += self.dx * dt
        self.dtheta += ddtheta * dt
        self.theta += self.dtheta * dt
        self.theta = arctan2(sin(self.theta), cos(self.theta))

    # Uruchomienie symulacji
    # Zmienna sandbox mówi o tym, czy symulacja ma zostać przerwana w przypadku nieudanego sterowania -
    # - to znaczy takiego, które pozwoliło na zbyt duże wychylenia iksa lub na zbyt poziomo położenie wahadła
    def run(self, sandbox, frameskip=20):
        self.sandbox = sandbox
        self.frameskip = frameskip
        self.init_image()
        timer = QtCore.QTimer(self)
        timer.timeout.connect(self.single_loop_run)
        timer.start(1)

    # n - krotne obliczenie następnego stanu układu
    # Gdzie n - to frameskip
    def single_loop_run(self):
        for i in range(self.frameskip + 1):
            dis = next(self.disruption, 0)
            control = self.fuzzy_control(self.x, self.theta, self.dx, self.dtheta)
            F = dis + control
            self.count_state_params(F)
            if not self.sandbox:
                if self.x < -self.x_max or self.x > self.x_max or np.abs(self.theta) > np.pi / 3:
                    exit(1)
        self.update()

    # Regulator rozmyty, który trzeba zaimplementować

    # uznałam taką nazwę za w miarę adekwatną, bo jest to taka przybliżona, wyostrzona? sigmoida
    # zwraca wartość f(w) funkcji, która zmienia się liniowo od (x0,0) do (x1,1) i:
    # jeśli fragment liniowy jest malejący - jest równa 0 dla x>x0 i 1 dla x<x1 (wtedy x1<x0)
    # jeśli rosnący - odwrotnie
    # pomocnicza fukcja do rozmywania wejść i wyjścia

    def f_sigmoidalna(self, w, x0, x1):
        # y punktu o x = w leżącego na prostej przechodzącej przez (x0, 0) i (x1, 1)
        a = 1 / (x1 - x0)
        b = -x0 * a
        #y = ax + b
        wartosc = a * w + b
        if wartosc > 1:
            return 1
        elif wartosc < 0:
            return 0

        return wartosc

    # rozmycie wejść - wejścia są porozmywane na lewą i prawą stronę, niektóre przyjmują 0 poza pewnym zakresem, jest
    # też pion dla wahadła ustawionego w pionie
    def rozmycie(self, theta, x, dx, dtheta):

        if abs(theta) < np.pi / 6:
            lewo = self.f_sigmoidalna(theta, -np.pi / 12, np.pi / 6)
            prawo = self.f_sigmoidalna(theta, np.pi / 12, -np.pi / 6)
        else:
            lewo = 0
            prawo = 0

        # pion - wahadło w pionie
        if lewo == prawo:
            pion = 1
        else:
            pion = 1 - max(prawo, lewo)


        # dtheta_l - wahadło porusza się w lewo (przeciwnie do wskazówek zegara)
        if abs(dtheta) < 0.5:
            dtheta_l = self.f_sigmoidalna(dtheta, -0.05, 0.35)
            dtheta_p = self.f_sigmoidalna(dtheta, 0.05, -0.35)
        else:
            dtheta_l = 0
            dtheta_p = 0

        # lewo_wozek - wózek znajduje się na lewo od 0
        lewo_wozek = self.f_sigmoidalna(x, 30, -100)
        prawo_wozek = self.f_sigmoidalna(x, -30, 100)

        if lewo_wozek == prawo_wozek:
            srodek = 1
        else:
            srodek = 1 - max(prawo_wozek, lewo_wozek
                                 )
        # dx_lewo - wózek jedzie w lewo
        dx_lewo = self.f_sigmoidalna(dx, 3, -12)
        dx_prawo = self.f_sigmoidalna(dx, -3, 12)

        szybkosc = self.f_sigmoidalna(abs(dx), 0, 12)

        # predkosc_lewo i predkosc_prawo to nie najszczęśliwsze nazwy, ale nie planowałam wtedy, że będę też używać
        # prędkości wózka i tak już je zostawiłam
        rozmyte = {'wahadlo_lewo': lewo, 'wahadlo_prawo': prawo, 'wozek_lewo': lewo_wozek,
                   'wozek_prawo': prawo_wozek, 'predkosc_lewo': dtheta_l, 'predkosc_prawo': dtheta_p,
                   'wozek_w_lewo': dx_lewo, 'wozek_w_prawo': dx_prawo, 'pion': pion, 'srodek': srodek, 'szybkosc': szybkosc}
        #  print(f'rozmyte: {rozmyte}')
        return rozmyte

    def lub(self, a, b, c=0, d=0):
        return max(a, b, c, d)

    def oraz(self, a, b, c=1, d=1):
        return min(a, b, c, d)

    def dopelnienie(self, a):
        return 1 - a

    # dla przypomnienia: predkosc_lewo to prędkość wahadła przeciwnie do wskazówek zegara, a wozek_w_lewo to prędkość
    # wózka w lewo
    # podjęłam mnóstwo prób, korzystając z różnych zmiennych, nie usuwałam już niewykorzystanych
    def baza_regul(self, wahadlo_lewo, wahadlo_prawo, wozek_lewo, wozek_prawo, predkosc_lewo, predkosc_prawo,
                   wozek_w_lewo, wozek_w_prawo, pion, srodek, szybkosc):
        # mocno w lewo
        fl_duza1 = wahadlo_lewo
        fl_duza2 = self.oraz(wozek_w_prawo, srodek, szybkosc)
        fl_duza = self.lub(fl_duza1, fl_duza2)

        # stoi:
        # fl_mala = self.lub(self.oraz(self.lub(wahadlo_lewo, wozek_prawo), wahadlo_lewo),wahadlo_lewo)
        fl_mala1 = self.oraz(wahadlo_lewo, wozek_lewo)
        fl_mala2 = self.oraz(self.dopelnienie(wozek_prawo), self.dopelnienie(wahadlo_prawo))
        fl_mala = self.oraz(fl_mala1, fl_mala2)
        fl_mala = self.lub(fl_mala, self.oraz(wozek_lewo, wozek_w_prawo, pion))

        fp_duza1 = wahadlo_prawo
        fp_duza2 = self.oraz(wozek_w_lewo, srodek, szybkosc)
        fp_duza = self.lub(fp_duza1, fp_duza2)

        fp_mala1 = self.oraz(wahadlo_prawo, wozek_prawo)
        fp_mala2 = self.oraz(self.dopelnienie(wozek_lewo), self.dopelnienie(wahadlo_lewo))
        fp_mala = self.oraz(fp_mala1, fp_mala2)
        fp_mala = self.lub(fp_mala, self.oraz(wozek_prawo, wozek_w_lewo, pion))
        # # f0 = self.lub(self.oraz(wahadlo_prawo, wahadlo_lewo), self.oraz(wozek_lewo, wozek_prawo))
        #f01 = self.lub(self.oraz(srodek, wahadlo_lewo, predkosc_prawo), self.oraz(srodek, wahadlo_prawo, predkosc_lewo))
        #f02 = self.lub(self.oraz(predkosc_prawo, wozek_w_prawo), 0)
        #f03 = self.oraz(pion, srodek)
        f01 = self.oraz(pion, srodek, szybkosc)
        f02 = 0
        f0 = 0

        mi = {'mi_mocno_w_lewo': fl_duza, 'mi_lekko_w_lewo': fl_mala, 'mi_lekko_w_prawo': fp_mala,
              'mi_mocno_w_prawo': fp_duza, 'mi_nie_ruszaj': f0}
        return mi

    # f. pomocnicza do rozmywania wyjścia, wykorzystuje f. f_sigmoidalna(), tworzy fragment wyjścia w kształcie trapezu
    # zwraca listę 2-elementowych list, każda z tych wewnętrznych list to [wartość F, waga]
    # ta lista list reprezentuje pojedynczy fragment wyjścia, np. "duża siła w lewo"
    # argumenty: wartość, do której waga danego fragmentu wyjścia ma być równa 0, od której ma być znowu równa 0,
    # do której ma być równa 1 i od której ma być równa 1 (a w pozostałych przedziałach będzie się zmieniała liniowo
    # od 0 do 1 lub odwrotnie), początek i koniec zakresu siły, czyli całego wykresu oraz krok, co jaki mają być brane
    # wartości F do listy
    def rozmycie_fragmentu_wyjscia(self, do0, od0, do1, od1, poczatek, koniec, krok):
        wyjscie = list()
        # ten fragment dotyczy dużej siły w lewo - dla początku zakresu, czyli F<<0 duża siła w lewo jest równa 1
        if od1 == poczatek:
            for i in range(poczatek, koniec, krok):
                wyjscie.append([i, self.f_sigmoidalna(i, od0, do1)])
        # ten dotyczy dużej siły w prawo, bo jest równa 1 dla końca zakresu
        elif do1 == koniec:
            for i in range(poczatek, koniec, krok):
                wyjscie.append([i, self.f_sigmoidalna(i, do0, od1)])
        # a to dla fragmentów wykresu wyjścia, które nie są trapezami prostokątnymi:)
        else:
            for i in range(poczatek, do1, krok):
                wyjscie.append([i, self.f_sigmoidalna(i, do0, od1)])
            for i in range(do1, koniec, krok):
                wyjscie.append([i, self.f_sigmoidalna(i, od0, do1)])

        return wyjscie

    # rozmycie wyjścia z wykorzystaniem powyższej funkcji, ale jeszcze etap bez obcięcia wykresu wg mi
    def rozmycie_wyjscia(self):
        # lista takich list: [wartość F, waga?]
        poczatek = -150
        koniec = 151
        krok = 10
        p1 = -70
        p2 = -40
        p3 = -20
        p4 = 0
        o_flduza = self.rozmycie_fragmentu_wyjscia(koniec, p2, p1, poczatek, poczatek, koniec, krok)
        #o_flduza = self.rozmycie_fragmentu_wyjscia(koniec, -50, -90, poczatek, poczatek, koniec, krok)
        o_flmala = self.rozmycie_fragmentu_wyjscia(p1, p4, p3, p2, poczatek, koniec, krok)
        o_fpmala = self.rozmycie_fragmentu_wyjscia(-p4, -p1, -p2, -p3, poczatek, koniec, krok)
        o_fpduza = self.rozmycie_fragmentu_wyjscia(-p2, poczatek, koniec, -p1, poczatek, koniec, krok)
        # o_f0 = list()
        # for i in range(poczatek, koniec, krok):
        #     o_f0.append([i, 0])
        o_f0 = self.rozmycie_fragmentu_wyjscia(p3, -p3, p4, -p4, poczatek, koniec, krok)

        output = {'mocno_w_lewo': o_flduza, 'lekko_w_lewo:': o_flmala, 'lekko_w_prawo': o_fpmala,
                  'mocno_w_prawo': o_fpduza, 'nie ruszaj': o_f0}
        return output

    # tutaj jest kontynuacja 3. etapu - wykres jest przycinany zgodnie z f. przynależności mi (zrealizowane poprzez
    # branie minimum z wagi przypisanej w powyższej funkcji i z mi), a następnie znajdowany jest środek ciężkości, czyli
    # wartość wyjściowa - wartość siły F
    def wyostrzenie(self, output_lista, mi_lista):
        licznik = 0
        mianownik = 0
        kontur = list()
        for i in range(len(output_lista[0])):
            a = list()
            for j in range(len(output_lista)):
                # obcięcie składowych wykresu wyjścia - minimum z rozmytego wyjścia i wartości f. przynależności
                output_lista[j][i][1] = min(output_lista[j][i][1], mi_lista[j])
                a.append([output_lista[j][i][0], output_lista[j][i][1]])
            # kontur wykresu wyjścia - maksimum z obciętych składowych wykresu wyjścia
            # kontur: [[wartoscF, waga], ...]
            kontur.append([a[0][0], max(a[0][1], a[1][1], a[2][1], a[3][1], a[4][1])])

            # wyznaczenie środka ciężkości na podstawie konturu zrealizowałam poprzez średnią ważoną
            # w liczniku sumuję wartości siły pomnożone przez ich wagi, a w mianowniku sumuję wagi
            licznik += kontur[i][0] * kontur[i][1]
            mianownik += kontur[i][1]

        if mianownik == 0:
            return 0
        sila = round(licznik / mianownik, 5)
        return sila

    # w tej funkcji zostają użyte wyżej opisane funkcje
    def fuzzy_control(self, x, theta, dx, dtheta):
        # print(theta*180/(np.pi))
        fuzz = self.rozmycie(theta, x, dx, dtheta)
        mi = self.baza_regul(fuzz['wahadlo_lewo'], fuzz['wahadlo_prawo'], fuzz['wozek_lewo'], fuzz['wozek_prawo'],
                             fuzz['predkosc_lewo'], fuzz['predkosc_prawo'], fuzz['wozek_w_lewo'], fuzz['wozek_w_prawo'],
                             fuzz['pion'], fuzz['srodek'], fuzz['szybkosc'])
        mi = list(mi.values())
        output = list((self.rozmycie_wyjscia()).values())
        sila = self.wyostrzenie(output, mi)
        return sila


if __name__ == '__main__':
    app = QtWidgets.QApplication(argv)
    # Dla każdego pliku występują inne zakłócenia
    # Different disturbances occur for each file
    argv.append('5.txt')
    if len(argv) > 1:
        ip = InvertedPendulum(f_name=argv[1])
    else:
        ip = InvertedPendulum(x0=90, dx0=0, theta0=0, dtheta0=0.1, ih=800, iw=1000, h_min=-80, h_max=80)
    ip.run(sandbox=True)
    exit(app.exec())
