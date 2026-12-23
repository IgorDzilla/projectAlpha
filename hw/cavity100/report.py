"""Сравнение с Res_1 и три мини-отчёта."""
import csv
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import numpy as np
from run import CFL, GRIDS, HERE, ROOT, case

sys.path.insert(0, str(ROOT))
from plot_cavity import load, centerline, vortex_center

REF = {k: np.loadtxt(HERE/'Res_1'/f'{k}.txt').T for k in 'uv'}
NAVY, TEAL, MUTED = '#112d46', '#006f68', '#496076'
COLORS = ['#d98128', '#5574bd', TEAL]
plt.rcParams.update({'pdf.fonttype': 42, 'font.size': 9, 'text.color': NAVY,
                     'axes.edgecolor': '#a7bcca', 'axes.labelcolor': NAVY,
                     'xtick.color': MUTED, 'ytick.color': MUTED})


def analyze(c, n):
    path = case(c, n)
    meta = dict(line.split('=') for line in (path/'run.txt').read_text().splitlines())
    expected = dict(nx=n, ny=n, reynolds=100, mach=.05, cfl=c, lid_velocity=1,
                    initial_density=1, alternate=1, tolerance=1e-5)
    assert all(float(meta[k]) == v for k, v in expected.items())
    assert meta['stop'] == 'steady' and meta['scheme'] == 'maccormack'
    with (path/'history.csv').open() as stream:
        last = list(csv.DictReader(stream))[-1]
    assert float(last['residual']) < 1e-5 and last['step'] == meta['accepted_steps']
    x, y, field = load(path/'solution.csv', meta)
    assert all(np.isfinite(field[k]).all() for k in field.dtype.names)
    vx, vy = vortex_center(x, y, field, 1)
    row = dict(cfl=c, nodes=n, h=1/(n-1), steps=int(last['step']), t=float(last['time']),
               residual=float(last['residual']), vortex_x=vx, vortex_y=vy)
    profiles = {}
    points = []
    for k, axis, values in [('u', y, centerline(field['u'])), ('v', x, centerline(field['v'].T))]:
        pos, ref = REF[k]
        assert len(pos) == 17 and axis[0] <= min(pos) and max(pos) <= axis[-1]
        calc = np.interp(pos, axis, values)
        error = calc - ref
        i = np.argmax(abs(error))
        row[k+'_max'] = abs(error[i])
        row[k+'_rms'] = np.sqrt(np.mean(error**2))
        row[k+'_position'] = pos[i]
        row[k+'_calc'] = calc[i]
        row[k+'_ref'] = ref[i]
        profiles[k] = axis, values, error
        points.extend(dict(cfl=c, nodes=n, component=k, coordinate=p, reference=r,
                           computed=a, difference=e) for p,r,a,e in zip(pos,ref,calc,error))
    return row, profiles, points, (x, y, field)


def num(x, digits=4):
    return f'{x:.{digits}f}'.replace('.', ',')


def page(index, c, data):
    fig = plt.figure(figsize=(8.27, 11.69))
    def label(x,y,s,size=10,color=NAVY,bold=False,align='left'):
        fig.text(x, 1-y, s, fontsize=size, color=color, weight='bold' if bold else 'normal',
                 va='center', ha=align)
    def band(y,h,color):
        fig.add_artist(Rectangle((.065,1-y-h),.87,h,facecolor=color, zorder=-1))
    label(.066,.045,'МАК-КОРМАК    /    ДВУМЕРНОЕ ТЕЧЕНИЕ',9,TEAL,True)
    label(.934,.045,f'СЕРИЯ   0{index}   /   03',9,TEAL,True,'right')
    label(.065,.092,'Каверна с движущейся крышкой',21,NAVY,True)
    label(.066,.133,f'Re = 100     •     CFL = {num(c,1)}     •     Ma = 0,05     •     Квадрат 1 × 1 м',12,TEAL,True)
    label(.066,.169,'Крышка движется вправо со скоростью 1 м/с. На остальных стенках и в углах скорость нулевая.')
    label(.066,.189,'Изначально газ покоится. В схеме Мак-Кормака направления разностей чередуются.')
    label(.066,.228,'Скорость на центральных сечениях',13,NAVY,True)
    handles = []
    for j,k in enumerate('uv'):
        ax = fig.add_axes([.12+.455*j,.525,.35,.195])
        ax.set_title(['u при x = 0,5 м','v при y = 0,5 м'][j],fontsize=10,weight='bold')
        ax.grid(color='#e0e9ed',linewidth=.65)
        ax.axhline(0,color='#9bb4c2',lw=.8)
        ax.set(xlim=(0,1), ylim=[(-.3,1.08),(-.28,.22)][j],
               xlabel=['y, м','x, м'][j], ylabel=k+', м/с')
        for axis in (ax.xaxis,ax.yaxis):
            axis.set_major_formatter(FuncFormatter(lambda x,_: f'{x:g}'.replace('.',',')))
        for (row,profiles,_,_),color,style in zip(data,COLORS,['--',':','-']):
            n = row['nodes']
            line, = ax.plot(*profiles[k][:2],style,color=color,lw=1.6,label=f'{n}×{n}')
            if j == 0:
                handles.append(line)
        dot = ax.scatter(*REF[k],clip_on=False,s=20,facecolor='white',edgecolor=NAVY,lw=1,zorder=5,label='Res_1')
    fig.legend(handles=handles+[dot],loc='center',bbox_to_anchor=(.5,.457),ncol=4,frameon=False)
    label(.066,.585,'Отклонения от Res_1, м/с',13,NAVY,True)
    rows = [d[0] for d in data]
    table = [['Узлы','Шаги','t, с','max |Δu|','СКО u','max |Δv|','СКО v']]
    for r in rows:
        n = r['nodes']
        table.append([f'{n}×{n}', f"{r['steps']:,}".replace(',',' '), num(r['t'],2)] +
                     [num(r[key],5) for key in ('u_max','u_rms','v_max','v_rms')])
    for i,vals in enumerate(table):
        y = .608+i*.033
        band(y,.033,NAVY if not i else ['#eef4f7','#f7f9fb','#e2f2ef'][i-1])
        for x,v in zip([.18,.307,.406,.548,.66,.801,.916],vals):
            label(x,y+.0165,v,9,'white' if not i else NAVY,i==0,'right')
    label(.066,.763,'СКО — корень из среднего квадрата разностей по 17 точкам каждого профиля, включая стенки.',9,MUTED)
    label(.066,.782,'Скорости линейно интерполированы в координаты из u.txt и v.txt. Сетки указаны в узлах.',9,MUTED)
    rates = '  /  '.join(num(r['residual']*1e6,2) for r in rows)
    label(.066,.81,f'Стационар достигнут. Невязки по порядку строк — ({rates}) × 10⁻⁶ м/с² при допуске 10⁻⁵.',9,TEAL,True)
    a,b,d = rows
    label(.066,.85,'Что меняется при сгущении сетки',13,NAVY,True)
    label(.066,.88,f"От 33 до 129 узлов СКО по u снизилось в {num(a['u_rms']/d['u_rms'],2)} раза, по v — в {num(a['v_rms']/d['v_rms'],2)} раза.")
    label(.066,.902,f"На сетке 129×129 наибольшее отклонение u получено при y = {num(d['u_position'],3)} м. Расчёт даёт")
    label(.066,.924,f"{num(d['u_calc'])} м/с при значении {num(d['u_ref'])} м/с в Res_1. Для v максимум |Δv| при x = {num(d['v_position'],3)} м.")
    trend = 'вырос' if d['v_max'] > b['v_max'] else 'снизился'
    label(.066,.951,f"От 65 к 129 узлам максимум |Δv| {trend} с {num(b['v_max'],5)} до {num(d['v_max'],5)} м/с.",9,TEAL,True)
    label(.066,.971,f"Центр основного вихря на сетке 129×129     ({num(d['vortex_x'],3)}; {num(d['vortex_y'],3)}) м",9,MUTED)
    return fig


def flow_page(index, c, data):
    fig = plt.figure(figsize=(8.27, 11.69))
    def label(x, y, text, size=10, color=NAVY, bold=False, align='left'):
        fig.text(x, 1-y, text, fontsize=size, color=color, weight='bold' if bold else 'normal',
                 va='center', ha=align)

    label(.066,.045,'МАК-КОРМАК    /    КАВЕРНА С ДВИЖУЩЕЙСЯ КРЫШКОЙ',9,TEAL,True)
    label(.934,.045,f'СЕРИЯ   0{index}   /   03',9,TEAL,True,'right')
    label(.065,.092,'Стационарное течение в каверне',21,NAVY,True)
    label(.066,.133,f'Re = 100     •     CFL = {num(c,1)}     •     Ma = 0,05     •     Квадрат 1 × 1 м',12,TEAL,True)
    fmt = FuncFormatter(lambda v, _: f'{v:g}'.replace('.', ','))
    def draw(item, left, bottom, width, large=False):
        row, _, _, (x, y, field) = item
        ax = fig.add_axes([left, bottom, width, width*8.27/11.69])
        u, v = field['u'], field['v']
        speed = np.hypot(u, v)
        image = ax.pcolormesh(x, y, speed, shading='gouraud', cmap='viridis',
                              vmin=0, vmax=1, rasterized=True)
        ax.streamplot(x, y, u, v, color='white', linewidth=.68 if large else .5,
                      density=1.15 if large else .78, arrowsize=.85 if large else .64)
        ax.plot(row['vortex_x'], row['vortex_y'], marker='+', ms=10 if large else 7,
                mew=1.7, color='#ff9f45', zorder=5)
        ticks = np.linspace(0, 1, 6 if large else 3)
        ax.set(aspect='equal', xlim=(0,1), ylim=(0,1), xlabel='x, м', ylabel='y, м',
               xticks=ticks, yticks=ticks)
        ax.xaxis.set_major_formatter(fmt)
        ax.yaxis.set_major_formatter(fmt)
        ax.tick_params(labelsize=8, length=2)
        return image

    image = draw(data[2], .135, .405, .56, True)
    label(.135,.184,'129×129 узлов',12,NAVY,True)
    label(.695,.184,'Крышка движется вправо  →',10,TEAL,True,'right')
    label(.753,.184,'Скорость, м/с',10,NAVY,True)
    bar = fig.colorbar(image, cax=fig.add_axes([.758,.405,.029,.396]),
                       ticks=np.linspace(0,1,11), format=fmt)
    bar.ax.tick_params(labelsize=9)
    label(.066,.66,'Стрелки показывают направление течения. Оранжевый крест отмечает центр основного вихря.',9,MUTED)
    for item, left in zip(data[:2], [.135,.59]):
        row = item[0]
        n = row['nodes']
        label(left,.705,f'{n}×{n} узлов',11,NAVY,True)
        draw(item, left, .064, .302)
    return fig


def overview(rows):
    fig = plt.figure(figsize=(8.27, 11.69))
    def label(x,y,s,size=10,color=NAVY,bold=False,align='left'):
        fig.text(x, 1-y, s, fontsize=size, color=color, weight='bold' if bold else 'normal',
                 va='center', ha=align)
    label(.066,.045,'МАК-КОРМАК    /    КАВЕРНА С ДВИЖУЩЕЙСЯ КРЫШКОЙ',9,TEAL,True)
    label(.934,.045,'СВОДКА',9,TEAL,True,'right')
    label(.065,.092,'Влияние сетки и числа Куранта',21,NAVY,True)
    label(.066,.132,'Re = 100     •     Квадрат 1 × 1 м     •     Скорость крышки 1 м/с     •     Ma = 0,05',11,TEAL,True)
    label(.066,.17,'Все девять расчётов достигли стационара',14,NAVY,True)
    label(.066,.201,'Невязка R — максимум |Δu| и |Δv| по всем узлам между двумя проверками, делённый на Δt.')
    label(.066,.222,'Проверки проводились на чётных шагах с интервалом не менее 1 с. Порог R < 10⁻⁵ м/с².')
    for j,n in enumerate(GRIDS):
        ax = fig.add_axes([.126+.285*j,.572,.238,.163])
        ax.set_title(f'{n}×{n} узлов',fontsize=10,weight='bold')
        ax.set_yscale('log')
        ax.set(ylim=(3e-6,2),xlim=(0,20),xticks=[0,5,10,15,20],xlabel='t, с')
        ax.set_yticks([1,1e-2,1e-4,1e-5])
        if j == 0:
            ax.set_ylabel('R, м/с²')
        else:
            ax.tick_params(labelleft=False)
        ax.tick_params(labelsize=8)
        ax.grid(color='#e0e9ed',lw=.6)
        for c,color,style in zip(CFL,COLORS,['-', '--', ':']):
            with (case(c,n)/'history.csv').open() as stream:
                history = [(float(r['time']),float(r['residual'])) for r in csv.DictReader(stream)
                           if r['residual']]
            t,res = zip(*history)
            assert min(res[:-1]) >= 1e-5 > res[-1]
            ax.plot(t,res,style,lw=1.8,color=color,label='CFL = '+num(c,1))
        ax.axhline(1e-5,ls='--',color=NAVY,lw=.8,label='Допуск')
    fig.legend(*ax.get_legend_handles_labels(),loc='center',bbox_to_anchor=(.5,.505),
               ncol=4,frameon=False)
    label(.066,.548,'Стационарные профили в точках Res_1',13,NAVY,True)
    label(.066,.574,'СКО указано в м/с. В столбце R приведена невязка последней проверки в единицах 10⁻⁶ м/с².',9,MUTED)
    table = [['Узлы','CFL','Шаги','t, с','R','СКО u','СКО v']]
    for r in sorted(rows,key=lambda a:(a['nodes'],a['cfl'])):
        n = r['nodes']
        table.append([f'{n}×{n}', num(r['cfl'],1), f"{r['steps']:,}".replace(',',' '),
                      num(r['t'],3),num(r['residual']*1e6,3),num(r['u_rms'],6),num(r['v_rms'],6)])
    for i,vals in enumerate(table):
        y = .594+i*.024
        color = NAVY if not i else ['#eef4f7','#fafafa','#e2f2ef'][(i-1)//3]
        fig.add_artist(Rectangle((.065,1-y-.024),.87,.024,facecolor=color,zorder=-1))
        for x,v in zip([.18,.27,.41,.53,.626,.769,.916],vals):
            label(x,y+.012,v,9,'white' if not i else NAVY,i==0,'right')
    fine = [r for r in rows if r['nodes']==129]
    ratio = fine[0]['steps']/fine[-1]['steps']
    du,dv = [max(r[k] for r in fine)-min(r[k] for r in fine) for k in ('u_rms','v_rms')]
    label(.066,.869,'Насколько важен выбор CFL',13,NAVY,True)
    label(.066,.902,f'На сетке 129×129 при CFL = 0,6 до стационара потребовалось в {num(ratio,2)} раза меньше шагов,')
    label(.066,.924,f'чем при CFL = 0,2. Размах СКО по трём CFL составил {num(du,6)} м/с для u и {num(dv,6)} м/с для v.')
    label(.066,.956,'Для обеих скоростей переход от 65 к 129 узлам снизил СКО сильнее, чем смена CFL при 129 узлах.',9,TEAL,True)
    return fig


def save(name, records):
    with (HERE/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)


if __name__ == '__main__':
    rows, points = [], []
    datasets = [[analyze(c,n) for n in GRIDS] for c in CFL]
    for data in datasets:
        for row,_,pts,_ in data:
            rows.append(row)
            points.extend(pts)
    with PdfPages(HERE/'cavity100.pdf',metadata={'Title':'Мак-Кормак. Каверна при Re = 100'}) as pdf:
        fig = overview(rows)
        pdf.savefig(fig)
        plt.close(fig)
        for index,(c,data) in enumerate(zip(CFL,datasets),1):
            with PdfPages(HERE/f'series-{index}.pdf') as series:
                for render in (page, flow_page):
                    fig = render(index, c, data)
                    series.savefig(fig, dpi=240)
                    pdf.savefig(fig, dpi=240)
                    plt.close(fig)
    save('summary.csv',rows)
    save('comparison.csv',points)
