class GaloisField:
    def __init__(self, p, n):
        self.p = p  # Модуль
        self.n = n  # Степень расширения
        self.irreducible_poly = None  # Неприводимый многочлен
        self.field = []  # Элементы поля

    def mod_p(self, poly):
        """Приводим коэффициенты многочлена по модулю p."""
        return [coeff % self.p for coeff in poly]

    def poly_add(self, poly1, poly2):
        """Сложение двух многочленов в GF(p)."""
        max_len = max(len(poly1), len(poly2))
        result = [0] * max_len
        for i in range(len(poly1)):
            result[i] += poly1[i]
        for i in range(len(poly2)):
            result[i] += poly2[i]
        return self.mod_p(result)

    def poly_multiply(self, poly1, poly2):
        """Умножение двух многочленов в GF(p)."""
        result = [0] * (len(poly1) + len(poly2) - 1)
        for i, coeff1 in enumerate(poly1):
            for j, coeff2 in enumerate(poly2):
                result[i + j] += coeff1 * coeff2
        return self.mod_p(result)

    def poly_divmod(self, dividend, divisor):
        """
        Деление многочленов: возвращает (частное, остаток).
        :param dividend: Делимое (список коэффициентов).
        :param divisor: Делитель (список коэффициентов).
        :return: (Частное, Остаток).
        """
        if not divisor or divisor == [0]:
            raise ValueError("Деление на нулевой многочлен невозможно.")

        # divisor_degree = len(divisor) - 1
        divisor_lead_coeff = divisor[-1]
        quotient = [0] * (len(dividend) - len(divisor) + 1)
        remainder = dividend[:]

        while len(remainder) >= len(divisor):
            lead_term = (remainder[-1] * pow(divisor_lead_coeff, -1, self.p)) % self.p
            degree_diff = len(remainder) - len(divisor)
            term = [0] * degree_diff + [lead_term]
            quotient = self.poly_add(quotient, term)
            subtraction = self.poly_multiply(term, divisor)
            remainder = self.poly_add(remainder, [-c for c in subtraction])
            if remainder and remainder[-1] == 0:
                remainder.pop()  # Убираем старший нулевой коэффициент

        return self.mod_p(quotient), self.mod_p(remainder)

    def find_irreducible_polynomials(self):
        """
        Генерация всех неприводимых многочленов степени n над F_p.
        :return: Список всех неприводимых многочленов.
        """
        from itertools import product

        irreducible_polynomials = []
        for coeffs in product(range(self.p), repeat=self.n + 1):
            if coeffs[-1] == 0:  # Пропускаем многочлены с нулевым старшим коэффициентом
                continue
            poly = list(coeffs)
            if self.is_irreducible(poly):
                irreducible_polynomials.append(poly)

        return irreducible_polynomials

    def choose_irreducible_polynomial(self):
        """
        Находит и позволяет пользователю выбрать неприводимый многочлен.
        """
        print("\n\033[1;35mГенерация неприводимых многочленов степени n над F_p...\033[0m")
        irreducibles = self.find_irreducible_polynomials()

        if not irreducibles:
            raise ValueError("Неприводимые многочлены не найдены.")

        print("\n\033[1;35mСписок найденных неприводимых многочленов:\033[0m")
        for idx, poly in enumerate(irreducibles, start=1):
            print(f"{idx}. {self.format_poly(poly)}")

        # Пользователь выбирает многочлен
        while True:
            try:
                choice = int(input("\nВыберите номер неприводимого многочлена: "))
                if not (1 <= choice <= len(irreducibles)):
                    raise ValueError("Некорректный выбор.")
                self.irreducible_poly = irreducibles[choice - 1]
                print(f"\n\033[1;35mВыбранный неприводимый многочлен:\033[0m {self.format_poly(self.irreducible_poly)}")
                break
            except ValueError as e:
                print(f"Ошибка: {e}. Попробуйте снова.")

    def is_irreducible(self, poly):
        """
        Проверяет, является ли многочлен неприводимым.
        :param poly: Многочлен (список коэффициентов).
        :return: True, если многочлен неприводим; иначе False.
        """
        degree = len(poly) - 1  # Степень многочлена
        if degree <= 1:
            return True  # Многочлены степени 0 и 1 всегда неприводимы

        # Перебираем все многочлены меньшей степени
        for degree1 in range(1, degree):  # Первая степень
            for divisor1 in self.generate_polynomials(self.p, degree1):
                for degree2 in range(1, degree - degree1 + 1):  # Вторая степень
                    for divisor2 in self.generate_polynomials(self.p, degree2):
                        # Умножаем два многочлена
                        product = self.poly_multiply(divisor1, divisor2)
                        if self.mod_p(product) == self.mod_p(poly):  # Сравниваем с исходным многочленом
                            return False  # Если нашли разложение, многочлен приводим
        return True

    def generate_irreducible_poly(self):
        """Генерация неприводимого многочлена степени n."""
        for poly in self.generate_polynomials(self.p, self.n):
            if self.is_irreducible(poly):
                self.irreducible_poly = poly
                return poly
        raise ValueError("Неприводимый многочлен не найден.")

    def generate_polynomials(self, p, degree):
        """
        Генерация всех многочленов степени degree над F_p.
        :param p: Модуль.
        :param degree: Максимальная степень многочленов.
        :return: Список всех возможных многочленов.
        """
        from itertools import product
        return [
            list(coeffs) for coeffs in product(range(p), repeat=degree + 1)
            if coeffs[-1] != 0  # Исключаем многочлены с нулевым старшим коэффициентом
        ]

    def build_field(self):
        """Построение поля Галуа GF(p^n)."""
        if not self.irreducible_poly:
            self.generate_irreducible_poly()
        self.field = [[i] for i in range(self.p)]
        for degree in range(1, self.n):
            self.field += self.generate_polynomials(self.p, degree)
        self.field = [self.poly_mod(p) for p in self.field]

    def poly_mod(self, poly):
        """Приведение многочлена по модулю неприводимого."""
        _, remainder = self.poly_divmod(poly, self.irreducible_poly)
        return remainder

    def find_generators(self):
        """Поиск образующих элементов поля."""
        all_elements = [e for e in self.field if e != [0]]
        generators = []
        for elem in all_elements:
            powers = {tuple(elem)}
            current = elem
            for _ in range(len(self.field) - 2):
                current = self.poly_mod(self.poly_multiply(current, elem))
                powers.add(tuple(current))
            if len(powers) == len(self.field) - 1:
                generators.append(elem)
        return all_elements, generators

    def poly_neg(self, poly):
        """
        Находит противоположный многочлен для poly в поле Галуа.
        Сложение осуществляется поэлементно с каждым элементом поля,
        пока сумма не станет нулевой (в поле Галуа).

        :param poly: Многочлен (список коэффициентов).
        :return: Противоположный многочлен (список коэффициентов).
        """
        # Перебираем все элементы поля Галуа и ищем тот, который при сложении с poly даст 0.
        for elem in self.field:
            # Сложение многочленов в поле Галуа
            result = self.poly_add(poly, elem)

            # Если сумма равна нулю, то нашли противоположный многочлен
            if self.format_poly(result) == '0':  # [0] — это нулевой многочлен
                return elem

        raise ValueError("Не удалось найти противоположный многочлен.")

    def find_inverse(self, poly):
        """
        Нахождение обратного элемента для многочлена в поле Галуа.
        :param poly: Многочлен (список коэффициентов).
        :return: Обратный многочлен (список коэффициентов).
        """
        if poly == [0]:
            raise ValueError("Обратного элемента для нулевого многочлена не существует.")

        # Перебираем все элементы поля Галуа и ищем обратный
        for candidate in self.field:
            # Умножаем исходный многочлен на candidate и проверяем, что результат равен единице
            product = self.poly_multiply(poly, candidate)
            product = self.poly_mod(product)  # Приводим по модулю
            if self.format_poly(product) == '1':  # Если результат умножения равен 1, нашли обратный элемент
                return candidate

        raise ValueError(f"Обратный элемент для {poly} не найден.")

    def format_poly(self, poly):
        """Форматируем многочлен для красивого вывода."""
        terms = []
        for i, coeff in enumerate(poly):
            if coeff:
                if i == 0:
                    terms.append(f"{coeff}")
                elif i == 1:
                    terms.append(f"{coeff}x")
                else:
                    terms.append(f"{coeff}x^{i}")
        return " + ".join(reversed(terms)) if terms else "0"

    def parse_poly(self, poly_str):
        """Разбирает строку вида '1x^2 + 1x + 1' в массив коэффициентов."""
        terms = poly_str.replace(" ", "").split("+")
        max_degree = 0
        coefficients = {}

        for term in terms:
            if "x^" in term:
                coeff, degree = term.split("x^")
                degree = int(degree)
            elif "x" in term:
                coeff, degree = term.split("x")
                degree = 1
            else:
                coeff, degree = term, 0

            coeff = int(coeff) if coeff else 1
            coefficients[degree] = coeff
            max_degree = max(max_degree, degree)

        result = [coefficients.get(i, 0) for i in range(max_degree + 1)]
        return result

    def decompose_elements(self, generator):
        """Разложение элементов мультипликативной группы по степеням образующего."""
        decomposition = {}
        current = generator  # Начальное значение — сам генератор

        for power in range(1, len(self.field)):  # Степени от 1 до p^n-1
            decomposition[tuple(current)] = f"{self.format_poly(generator)}^{power}"
            current = self.poly_mod(self.poly_multiply(current, generator))  # Возведение в следующую степень

        return decomposition

    def poly_power(self, poly, exponent):
        """Возведение многочлена в степень в поле Галуа."""
        result = [1]  # Начальный элемент — единичный многочлен
        base = poly

        while exponent > 0:
            if exponent % 2 == 1:
                result = self.poly_mod(self.poly_multiply(result, base))
            base = self.poly_mod(self.poly_multiply(base, base))  # base^2
            exponent //= 2

        return result

    def power_element(self):
        """Метод для взаимодействия с пользователем и выполнения операции возведения в степень."""
        while True:
            try:
                # Запросить, хочет ли пользователь продолжить
                cont = input("\nХотите ли Вы выполнить возведение элемента в степень? (Да/Нет): ").strip().lower()
                if cont == "нет":
                    break
                # Ввод многочлена
                poly_str = input("Введите многочлен в поле Галуа (например, '1x^2 + 1x + 1'): ").strip()
                poly = self.parse_poly(poly_str)

                # Проверка принадлежности поля
                if tuple(poly) not in map(tuple, self.field):
                    raise ValueError("Введенный элемент не принадлежит полю Галуа.")

                # Ввод степени
                exponent = int(input("Введите степень, в которую хотите возвести элемент: "))

                # Возведение в степень
                result = self.poly_power(poly, exponent)

                # Вывод результата
                print(f"Результат возведения в степень {exponent} для многочлена {self.format_poly(poly)}:")
                print(f"{self.format_poly(result)}")

            except ValueError as e:
                print(f"Ошибка: {e}. Попробуйте снова.")

    def find_orders(self):
        """Метод для нахождения порядка всех элементов мультипликативной группы поля Галуа."""
        all_elements = [e for e in self.field if e != [0]]  # Все элементы, кроме нуля

        for poly in all_elements:
            order = 1
            result = poly

            # Начинаем искать порядок, возводя в степень
            while result != [1]:
                result = self.poly_power(poly, order)

                if self.format_poly(result) == '1':
                    print(f"Многочлен {self.format_poly(poly)} имеет порядок {order}.")
                    break
                order += 1

    def find_orders_with_power_elements(self):
        """Метод для нахождения порядка каждого элемента мультипликативной группы через power_element."""
        print('\n\033[1;35mПорядки элементов:\033[0m')
        all_elements = [e for e in self.field if e != [0]]  # Исключаем элемент 0
        for elem in all_elements:
            exponent = 1
            result = self.poly_power(elem, exponent)  # Начинаем с степени 1
            while result != [1] and exponent < self.p ** self.n - 1:
                exponent += 1
                result = self.poly_power(elem, exponent)  # Возведение в степень
                if self.format_poly(result) == '1':  # Если результат равен 1, то выводим порядок
                    print(f"Элемент {self.format_poly(elem)} имеет порядок {exponent}")
                    break

    def display_subgroup(self):
        """Метод для отображения подгруппы, образованной выбранным элементом."""
        while True:
            try:
                # Спрашиваем у пользователя, хочет ли он вывести подгруппу
                cont = input(
                    "\nХотите ли Вы вывести подгруппу, образованную выбранным элементом? (Да/Нет): ").strip().lower()
                if cont == "нет":
                    break

                # Ввод элемента
                elem_str = input("Введите элемент (например, '1x^2 + 1x + 1'): ").strip()
                elem = self.parse_poly(elem_str)

                # Проверка принадлежности поля
                if tuple(elem) not in map(tuple, self.field):
                    raise ValueError("Введенный элемент не принадлежит полю Галуа.")

                # Нахождение порядка элемента
                exponent = 1
                result = self.poly_power(elem, exponent)
                subgroup = [elem]  # Инициализация подгруппы
                while self.format_poly(result) != '1':
                    exponent += 1
                    result = self.poly_power(elem, exponent)
                    subgroup.append(result)

                # Формирование строки подгруппы
                elem_formatted = self.format_poly(elem)
                subgroup_formatted = ", ".join(self.format_poly(e) for e in subgroup)
                print(
                    f"H=<{elem_formatted}>={{({elem_formatted})^1, ..., ({elem_formatted})^{exponent}}}={{ {subgroup_formatted} }}")

            except ValueError as e:
                print(f"Ошибка: {e}. Попробуйте снова.")


if __name__ == "__main__":
    # Ввод данных с обработкой ошибок
    while True:
        try:
            p = int(input("Введите значение p (простое число): "))
            if p <= 1 or any(p % i == 0 for i in range(2, int(p ** 0.5) + 1)):
                raise ValueError("Число p должно быть простым.")
            break
        except ValueError as e:
            print(f"Ошибка: {e} Попробуйте снова.")

    while True:
        try:
            n = int(input("Введите значение n (степень расширения): "))
            if n <= 0:
                raise ValueError("n должно быть положительным числом.")
            break
        except ValueError as e:
            print(f"Ошибка: {e}. Попробуйте снова.")

    gf = GaloisField(p, n)

    # Генерация списка неприводимых многочленов
    print("\n\033[1;35mГенерация неприводимых многочленов...\033[0m")
    irreducibles = gf.find_irreducible_polynomials()

    if not irreducibles:
        raise ValueError("Неприводимые многочлены не найдены.")

    # Вывод списка неприводимых многочленов
    print("\n\033[1;35mСписок найденных неприводимых многочленов:\033[0m")
    for idx, poly in enumerate(irreducibles, start=1):
        print(f"{idx}. {gf.format_poly(poly)}")

    # Пользователь выбирает многочлен
    while True:
        try:
            choice = int(input("\nВыберите номер неприводимого многочлена: "))
            if not (1 <= choice <= len(irreducibles)):
                raise ValueError("Некорректный выбор.")
            gf.irreducible_poly = irreducibles[choice - 1]
            print(f"\n\033[1;35mВыбранный неприводимый многочлен:\033[0m {gf.format_poly(gf.irreducible_poly)}")
            break
        except ValueError as e:
            print(f"Ошибка: {e}. Попробуйте снова.")

    # Построение поля
    gf.build_field()
    print("\n\033[1;35mПоле Галуа:\033[0m")
    for poly in gf.field:
        print(gf.format_poly(poly))

    # Поиск элементов и генераторов
    all_elements, generators = gf.find_generators()

    # Вывод всех элементов мультипликативной группы
    print("\n\033[1;35mЭлементы мультипликативной группы:\033[0m")
    print(", ".join([gf.format_poly(elem) for elem in all_elements]))

    # Проверяем наличие образующих элементов
    if not generators:
        print("\n\033[1;35mОбразующие элементы мультипликативной группы отсутствуют.\033[0m")
    else:
        # Вывод образующих элементов
        print("\n\033[1;35mОбразующие элементы мультипликативной группы:\033[0m")
        print(", ".join([gf.format_poly(generator) for generator in generators]))

        # Ввод образующего элемента с обработкой ошибок
        while True:
            try:
                generator_str = input("\nВведите образующий элемент в формате (например, '1x^2 + 1x + 1'): ").strip()
                generator = gf.parse_poly(generator_str)
                # print(gf.find_inverse(generator))
                # Проверка принадлежности мультипликативной группе
                if tuple(generator) not in map(tuple, all_elements):
                    raise ValueError("Введенный элемент не принадлежит мультипликативной группе.")

                # Проверка, является ли элемент образующим
                if tuple(generator) not in map(tuple, generators):
                    raise ValueError("Введенный элемент не является образующим элементом.")

                break
            except ValueError as e:
                print(f"Ошибка: {e} Попробуйте снова.")

        # Разложение элементов мультипликативной группы
        decomposition = gf.decompose_elements(generator)

        # Вывод разложения
        print("\n\033[1;35mРазложение элементов мультипликативной группы:\033[0m")
        for elem, decomposition_str in decomposition.items():
            print(f"{gf.format_poly(list(elem))} = {decomposition_str}")

        # Формируем строку F_p^n = <образующий> = {...} = {...}
        powers_representation = []
        elements_representation = []
        current = generator

        for power in range(1, len(gf.field)):
            powers_representation.append(f"{gf.format_poly(generator)}^{power}")
            elements_representation.append(gf.format_poly(current))
            current = gf.poly_mod(gf.poly_multiply(current, generator))

        group_representation_str = (
            f"F_{gf.p}^{gf.n} = <{gf.format_poly(generator)}> = "
            f"{{{', '.join(powers_representation)}}} = "
            f"{{{', '.join(elements_representation)}}}"
        )

        # Вывод пояснения и строки F_p^n
        print("\n\033[1;35mF_p^n как степени выбранного образующего и их значения в поле:\033[0m")
        print(group_representation_str)

    # Вывод порядка каждого элемента
    gf.find_orders_with_power_elements()
    # Возведение элемента в степень
    gf.power_element()
    # Вывод подгруппы, образованной выбранным элементом
    gf.display_subgroup()
    # Запрос на выполнение операции с обработкой ошибок
    while True:
        user_choice = input(
            "\nХотите ли Вы выполнить сложение/умножение многочленов-элементов поля Галуа? (Да/Нет): ").strip().lower()
        if user_choice == "нет":
            break
        elif user_choice == "да":
            try:
                # Выбор операции
                operation = input("Какую операцию необходимо выполнить: сложение (1), умножение (2)? ").strip()
                if operation not in {"1", "2"}:
                    raise ValueError("Введите 1 для сложения или 2 для умножения.")

                result = []

                # Ввод многочленов
                poly1_str = input("Введите первый многочлен: ").strip()
                poly2_str = input("Введите второй многочлен: ").strip()
                poly1 = gf.parse_poly(poly1_str)
                poly2 = gf.parse_poly(poly2_str)

                if tuple(poly1) not in map(tuple, gf.field) or tuple(poly2) not in map(tuple, gf.field):
                    raise ValueError("Один из введенных многочленов не принадлежит полю Галуа.")

                # Выполнение операции
                operation_str = "Сложение" if operation == "1" else "Умножение"
                if operation == "1":
                    result = gf.poly_add(poly1, poly2)
                elif operation == "2":
                    result = gf.poly_mod(gf.poly_multiply(poly1, poly2))

                # Вывод результата
                print(
                    f"\033[1;35m{operation_str} многочленов {gf.format_poly(poly1)} и {gf.format_poly(poly2)}:\033[0m")
                print(f"\033[1;35mРезультат:\033[0m {gf.format_poly(result)}")
            except ValueError as e:
                print(f"Ошибка: {e}. Попробуйте снова.")
        else:
            print("Некорректный ввод. Ответьте Да или Нет.")
