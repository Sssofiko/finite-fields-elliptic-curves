def input_curve_parameters():
    """
    Запрашивает у пользователя ввод параметров эллиптической кривой.

    Возвращает:
        tuple: Кортеж, содержащий модуль простого поля p, и коэффициенты a и b.
    """
    while True:
        try:
            p = int(input("Введите простое число (p): "))
            if p <= 2 or not is_prime(p):
                raise ValueError("p должно быть простым числом, больше 2.")

            a = int(input("Введите коэффициент a эллиптической кривой: "))
            b = int(input("Введите коэффициент b эллиптической кривой: "))

            # Проверка на гладкость кривой
            discriminant = (-4 * a ** 3 - 27 * b ** 2) % p
            if discriminant == 0:
                raise ValueError("Недопустимые коэффициенты: кривая не является гладкой.")

            print(f"\n\033[0;34mЭллиптическая кривая задана уравнением:\033[0m y^2 = x^3 + {a}x + {b} над полем F_{p}")
            print(f"Проверка гладкости: дискриминант = {discriminant}, кривая корректна.")
            return p, a, b

        except ValueError as e:
            print(f"Ошибка: {e}. Убедитесь, что вы вводите корректные числовые значения.")


def is_prime(n):
    """
    Проверяет, является ли число простым.

    Аргументы:
        n (int): Проверяемое число.

    Возвращает:
        bool: True, если n простое, иначе False.
    """
    if n <= 1:
        return False
    if n <= 3:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def generate_field(p):
    """
    Генерирует конечное поле Fp с положительными и отрицательными вычетами.

    Аргументы:
        p (int): Простое число, определяющее модуль поля.

    Возвращает:
        list: Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.
    """
    field = [(i if i <= p // 2 else i - p) for i in range(p)]
    return field


def find_quadratic_residues(p):
    """
    Находит все квадратичные вычеты в поле Fp.

    Аргументы:
        p (int): Простое число, определяющее модуль поля.

    Возвращает:
        list: Список всех значений, из которых можно извлечь квадратный корень в поле Fp.
    """
    residues = set()
    for x in range(p):
        residues.add((x ** 2) % p)
    residues = sorted(residues)
    print(f"Квадратный корень в поле F_{p} может быть извлечен из следующих значений: {residues}")
    return residues


def find_elliptic_curve_points(p, a, b, field, show_calculations=False):
    """
    Находит все точки эллиптической кривой y^2 = x^3 + ax + b над полем Fp.

    Аргументы:
        p (int): Простое число, определяющее модуль поля.
        a (int): Коэффициент a эллиптической кривой.
        b (int): Коэффициент b эллиптической кривой.
        field (list): Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.
        show_calculations (bool): Выводить ли промежуточные вычисления.

    Возвращает:
        list: Список точек эллиптической кривой.
    """
    residues = find_quadratic_residues(p)
    points = [0]  # Бесконечно удаленная точка
    positive_field = [x for x in field if x >= 0]

    for x in field:
        y_squared = (x ** 3 + a * x + b) % p
        if show_calculations:
            print(f"x = {x}: y^2 = {y_squared} (mod {p})")
        if y_squared in residues:
            for y in positive_field:
                if (y ** 2) % p == y_squared:
                    points.append((x, y))
                    if y != 0:
                        points.append((x, -y))
                    if show_calculations and y != 0:
                        print(f"  Найдены точки: ({x}, {y}) и ({x}, {-y})")
                    if show_calculations and y == 0:
                        print(f"  Найдена точка: ({x}, {y})")

    print(
        f"\033[0;34mУравнению эллиптической кривой y^2 = x^3 + {a}x + {b} над полем F_{p} соответствует {len(points)} точек.\033[0m")
    print(f"\033[0;34mГруппа точек эллиптической кривой:\033[0m {points}")
    return points


def elliptic_curve_addition(P, Q, a, mod, field):
    """
    Выполняет сложение двух точек P и Q на эллиптической кривой, учитывая три случая.

    Аргументы:
        P (tuple): Точка P в формате (x, y).
        Q (tuple): Точка Q в формате (x, y).
        a (int): Коэффициент a эллиптической кривой.
        mod (int): Простое число, определяющее модуль поля.
        field (list): Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.

    Возвращает:
        tuple: Результат сложения точек в формате (x, y).
    """
    x1, y1 = P
    x2, y2 = Q

    # Проверка случая P != Q и x1 != x2
    if (y1 == 0 and x1 == 0):
        x3 = x2
        y3 = y2
        return bring_point_to_field((x3, y3), field, mod)
    elif (y2 == 0 and x2 ==0):
        x3 = x1
        y3 = y1
        return bring_point_to_field((x3, y3), field, mod)

    elif P != Q and x1 != x2:
        # Вычисляем наклон с учетом модуля
        slope = ((y2 - y1) * pow(x2 - x1, -1, mod)) % mod
        # Вычисляем x3 и y3 по формуле с учетом модуля
        x3 = (slope ** 2 - x1 - x2) % mod
        y3 = (slope * (x1 - x3) - y1) % mod
        return bring_point_to_field((x3, y3), field, mod)

    # Проверка случая P != Q и x1 == x2
    elif P != Q and x1 == x2:
        return (0, 0)  # Нулевая точка на кривой

    # Проверка случая P == Q (удвоение точки)
    elif P == Q:
        if y1 == 0:
            return (0, 0)  # Если y1 == 0, результат также нулевая точка
        # Вычисляем наклон для удвоения точки с учетом модуля
        slope = ((3 * x1 ** 2 + a) * pow(2 * y1, -1, mod)) % mod
        # Вычисляем x3 и y3 по формуле с учетом модуля
        x3 = (slope ** 2 - 2 * x1) % mod
        y3 = (slope * (x1 - x3) - y1) % mod
        return bring_point_to_field((x3, y3), field, mod)

    # Если точки не совпадают и не попадают под вышеперечисленные условия
    return None


def bring_point_to_field(point, field, p):
    """
    Приводит координаты точки в заданное поле.

    Аргументы:
        point (tuple): Точка в формате (x, y).
        field (list): Поле Fp с минимизированными значениями.
        p (int): Простое число, определяющее модуль поля.

    Возвращает:
        tuple: Точка, приведенная в поле Fp.
    """
    x, y = point
    if x not in field:
        x %= p
        if x > p // 2:
            x -= p
    if y not in field:
        y %= p
        if y > p // 2:
            y -= p
    return x, y


def find_point_orders(points, p, a, field):
    """
    Находит порядок каждой точки эллиптической кривой.

    Аргументы:
        points (list): Список точек эллиптической кривой.
        p (int): Простое число, определяющее модуль поля.
        a (int): Коэффициент a эллиптической кривой.
        field (list): Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.

    Возвращает:
        dict: Словарь, где ключи — точки, значения — их порядки.
    """
    orders = {}
    group_order = len(points)
    for P in points:
        if P == 0:
            orders[P] = 1
            continue
        Q = P
        order = 1
        while Q != (0, 0):
            Q = elliptic_curve_addition(P, Q, a, p, field)
            order += 1
        orders[P] = order
        print(f"Точка {P} имеет порядок {order}.")
    return orders


def is_group_cyclic(orders, group_order):
    """
    Определяет, является ли группа циклической и находит все порождающие элементы.

    Аргументы:
        orders (dict): Словарь порядков точек эллиптической кривой.
        group_order (int): Порядок группы (количество точек в группе).

    Возвращает:
        tuple: (bool, list) - True и список порождающих элементов, если группа циклическая, иначе False и пустой список.
    """
    generating_elements = [point for point, order in orders.items() if order == group_order]

    if generating_elements:
        print(f"Группа является циклической. Порождающие элементы: {generating_elements}")
        return True, generating_elements
    else:
        print("Группа не является циклической.")
        return False, []


def display_cyclic_group(p, a, b, generator, points):
    """
    Выводит представление циклической группы в формате:
    E_a_b(F_p)=<порождающий элемент>=...={все элементы группы}

    Аргументы:
        p (int): Простое число, определяющее модуль поля.
        a (int): Коэффициент a эллиптической кривой.
        b (int): Коэффициент b эллиптической кривой.
        generator (tuple): Порождающий элемент группы.
        points (list): Все элементы группы точек.

    Выводит:
        str: Строковое представление группы.
    """
    points_str = ", ".join(map(str, points))
    generator_str = "> = <".join(map(str, generator))  # Генераторы через "="
    print(f"E_{a}_{b}(F_{p}) = <{generator_str}> = {{ {points_str} }}")


def display_subgroups(orders, points, a, p, field):
    """
    Выводит подгруппы группы E_a_b(F_p) простого порядка.

    Аргументы:
        orders (dict): Словарь порядков точек эллиптической кривой.
        points (list): Список всех точек группы.
        a (int): Коэффициент a эллиптической кривой.
        p (int): Простое число, определяющее модуль поля.
        field (list): Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.
    """
    simple_orders = [order for order in set(orders.values()) if is_prime(order)]
    processed_generators = set()

    for order in simple_orders:
        for generator, gen_order in orders.items():
            if gen_order == order and generator not in processed_generators:
                subgroup = [0]
                current_point = generator

                # Составляем подгруппу, используя генератор
                for _ in range(order - 1):
                    subgroup.append(current_point)
                    current_point = elliptic_curve_addition(current_point, generator, a, p, field)

                # Проверяем, содержится ли другой элемент того же порядка в этой подгруппе
                equivalent_generators = [generator]
                for other_gen, other_order in orders.items():
                    if other_order == order and other_gen != generator:
                        current_point = other_gen
                        found_in_subgroup = True

                        for _ in range(order - 1):
                            if current_point not in subgroup:
                                found_in_subgroup = False
                                break
                            current_point = elliptic_curve_addition(current_point, other_gen, a, p, field)

                        if found_in_subgroup:
                            equivalent_generators.append(other_gen)

                # Отмечаем все элементы подгруппы как обработанные
                processed_generators.update(subgroup)

                # Формируем строку вывода
                subgroup_str = ", ".join(map(str, subgroup))
                generators_str = "> = <".join(map(str, equivalent_generators))
                print(f"H_{order} = <{generators_str}> = {{ {subgroup_str} }}")


def display_all_subgroups(orders, points, a, p, field):
    """
    Запрашивает у пользователя, нужно ли вывести все подгруппы, и выводит их в порядке возрастания порядков.

    Аргументы:
        orders (dict): Словарь порядков точек эллиптической кривой.
        points (list): Список всех точек группы.
        a (int): Коэффициент a эллиптической кривой.
        p (int): Простое число, определяющее модуль поля.
        field (list): Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.
    """
    user_input = input("Хотите вывести все подгруппы? (да/нет): ").strip().lower()
    if user_input != "да":
        return

    for order in sorted(set(orders.values())):  # Сортировка порядков подгрупп по возрастанию
        processed_generators = set()
        for generator, gen_order in orders.items():
            if gen_order == order and generator not in processed_generators:
                subgroup = [0]
                current_point = generator

                # Составляем подгруппу, используя генератор
                for _ in range(order - 1):
                    subgroup.append(current_point)
                    current_point = elliptic_curve_addition(current_point, generator, a, p, field)

                # Проверяем, содержится ли другой элемент того же порядка в этой подгруппе
                equivalent_generators = [generator]
                for other_gen, other_order in orders.items():
                    if other_order == order and other_gen != generator:
                        current_point = other_gen
                        found_in_subgroup = True

                        for _ in range(order - 1):
                            if current_point not in subgroup:
                                found_in_subgroup = False
                                break
                            current_point = elliptic_curve_addition(current_point, other_gen, a, p, field)

                        if found_in_subgroup:
                            equivalent_generators.append(other_gen)

                # Формируем строку вывода
                subgroup_str = ", ".join(map(str, subgroup))
                generators_str = "> = <".join(map(str, equivalent_generators))
                print(f"H_{order} = <{generators_str}> = {{ {subgroup_str} }}")

                # Отмечаем элементы текущей подгруппы как обработанные
                processed_generators.update(subgroup)


def calculate_multiple_point(points, a, p, field):
    """
    Запрашивает у пользователя точку и её кратность для вычисления новой точки кратности,
    пока пользователь не введёт "нет". Допускается ввод только "да" или "нет".

    Аргументы:
        points (list): Список всех точек группы.
        a (int): Коэффициент a эллиптической кривой.
        p (int): Простое число, определяющее модуль поля.
        field (list): Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.
    """
    while True:
        user_input = input(
            "\n\033[0;34mЖелаете осуществить вычисление точки заданной кратности? (да/нет):\033[0m ").strip().lower()
        if user_input == "нет":
            break
        elif user_input != "да":
            print("Ошибка: Введите 'да' или 'нет'.")
            continue

        try:
            x = int(input("Введите первую координату точки (x_P): "))
            y = int(input("Введите вторую координату точки (y_P): "))
            point = (x, y)

            if point not in points:
                print("Ошибка: Данной точки нет в группе точек эллиптической кривой.")
                continue

            k = int(input("Введите кратность: "))
            if k <= 0:
                print("Ошибка: Кратность должна быть положительным числом.")
                continue

            result_point = point
            for _ in range(k - 1):
                result_point = elliptic_curve_addition(result_point, point, a, p, field)

            print(f"\033[0;34mРезультат вычисления точки кратности {k}:\033[0m {result_point}")
        except ValueError:
            print("Ошибка: Введены некорректные данные.")


def add_two_points(points, a, p, field):
    """
    Запрашивает у пользователя точки для сложения и выполняет сложение, пока пользователь не введёт "нет".

    Аргументы:
        points (list): Список всех точек группы.
        a (int): Коэффициент a эллиптической кривой.
        p (int): Простое число, определяющее модуль поля.
        field (list): Поле Fp в виде списка вычетов с наименьшими абсолютными значениями.
    """
    while True:
        user_input = input("\n\033[0;34mЖелаете выполнить сложение двух точек? (да/нет):\033[0m ").strip().lower()
        if user_input == "нет":
            break
        elif user_input != "да":
            print("Ошибка: Введите 'да' или 'нет'.")
            continue

        try:
            x1 = int(input("Введите первую координату первой точки (x1): "))
            y1 = int(input("Введите вторую координату первой точки (y1): "))
            point1 = (x1, y1)

            x2 = int(input("Введите первую координату второй точки (x2): "))
            y2 = int(input("Введите вторую координату второй точки (y2): "))
            point2 = (x2, y2)

            # if point1 not in points or point2 not in points:
            #     print("Ошибка: Одна или обе точки отсутствуют в группе точек эллиптической кривой.")
            #     continue

            result_point = elliptic_curve_addition(point1, point2, a, p, field)
            print(f"\033[0;34mРезультат сложения точек {point1} и {point2}:\033[0m {result_point}")
        except ValueError:
            print("Ошибка: Введены некорректные данные.")


# Пример использования
if __name__ == "__main__":
    p, a, b = input_curve_parameters()
    field = generate_field(p)
    print(f"\n\033[0;34mПоле F_{p}:\033[0m {field}")
    show_calculations = input(
        "\nХотите вывести расчеты для поиска точек эллиптической кривой? (да/нет): ").strip().lower()

    if show_calculations == "да":
        points = find_elliptic_curve_points(p, a, b, field, show_calculations=True)
    elif show_calculations == "нет":
        points = find_elliptic_curve_points(p, a, b, field, show_calculations=False)
    else:
        raise ValueError("Ошибка: ответ должен быть 'да' или 'нет'.")

    print("\n\033[0;34mОпределение порядков точек:\033[0m")
    orders = find_point_orders(points, p, a, field)

    print("\n\033[0;34mПроверка цикличности группы:\033[0m")
    is_cyclic, generators = is_group_cyclic(orders, len(points))

    if is_cyclic:
        display_cyclic_group(p, a, b, generators, points)
        print(f"\033[0;34mПорядок группы:\033[0m {len(points)}")

    print("\n\033[0;34mВывод подгрупп простого порядка:\033[0m")
    display_subgroups(orders, points, a, p, field)

    print("\n\033[0;34mВывод всех подгрупп:\033[0m")
    display_all_subgroups(orders, points, a, p, field)

    calculate_multiple_point(points, a, p, field)

    add_two_points(points, a, p, field)
