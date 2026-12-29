from average_curvature import *
if __name__=='__main__':
    line=lambda n:[()]+[(i,) for i in range(n-1)]
    with Pool(10) as p:
        for n in (5,6,7,8): m,e=run(line(n),30000,60,p); print('line',n,f'<R> = {m:.4f} +- {e:.4f}',flush=True)
        for nm,pa in (('diamond',[(),(0,),(0,),(1,2)]),('collider then child',[(),(),(0,1),(2,)])): m,e=run(pa,100000,60,p); print(nm,f'<R> = {m:.4f} +- {e:.4f}',flush=True)
