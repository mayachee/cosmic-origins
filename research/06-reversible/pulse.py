from experiment import compile_solver,run,save,np
def main():
    lib=compile_solver()
    rows=[]
    for step in (.05,.025):
        _,normal=run(lib,a=.8,step=step)
        for u in (2.,4.,6.,10.,14.):
            _,pulse=run(lib,a=.8,step=step,kick=u)
            selected=pulse[:,9]==1
            assert (pulse[:,9]!=-1).all() and np.all(pulse[:,8]==1)
            k=pulse[selected,0]
            unperturbed=normal[selected,0]
            row=dict(step=step,u=u,eligible=int(selected.sum()),base_three=int(sum(unperturbed==3)),
                after_three=int(sum(k==3)),after_four=int(sum(k==4)),after_other=int(sum((k!=4)&(k!=3))),
                base_share=np.mean(unperturbed==3),return_share=np.mean(k==3),four_share=np.mean(k==4),
                any_recreation_upper=min(1.,18*.8*np.exp(-u/2)),
                return_upper=min(1.,16*.8*np.exp(-u/2)/np.sqrt(24.)))
            print(row)
            rows.append(row)
    save('interventions.csv',rows)
if __name__=='__main__': main()
