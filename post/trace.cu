// Positions in metres, velocities in m/s. The aperture admits point centres.
__device__ float sample(const float *f,float x,float y,float z,int k){
    float a=fminf(159.999f,fmaxf(0,80+x*4000));
    float b=fminf(159.999f,fmaxf(0,80+y*4000));
    float c=fminf(215.999f,fmaxf(0,z*4000-80));
    int i=(int)a,j=(int)b,l=(int)c;
    a-=i;b-=j;c-=l;
    float v=0;
    #pragma unroll
    for(int q=0;q<8;q++){
        int id=(((i+(q&1))*161+j+((q>>1)&1))*217+l+(q>>2))*3;
        v+=f[id+k]*(q&1?a:1-a)*(q&2?b:1-b)*(q&4?c:1-c);
    }
    return v;
}
extern "C" __global__ void track(const float* field,const float* seeds,float *paths,int *status,int n,int steps,float diameter,float speed,float scale){
    int id=blockDim.x*blockIdx.x+threadIdx.x;
    if(id>=n)return;
    float x=-.015f,y=seeds[id],z=seeds[n+id];
    float u=sample(field,x,y,z,0),v=sample(field,x,y,z,1),w=sample(field,x,y,z,2);
    float tau=1200*diameter*diameter/.018f;
    int state=0;
    for(int s=0;s<steps;s++){
        long long off=(long long)s*3*n+id;
        paths[off]=x;paths[off+n]=y;paths[off+2*n]=z;
        if(state)continue;
        float a=sample(field,x,y,z,0)-u,b=sample(field,x,y,z,1)-v,c=sample(field,x,y,z,2)-w;
        float re=diameter*1e6f*sqrtf(a*a+b*b+c*c);
        float drag=(re<1000?1+.15f*powf(re,.687f):.44f*re/24)/tau;
        float dt=scale*fminf(.0004f/speed,.00016f/fmaxf(.1f,sqrtf(u*u+v*v+w*w)));
        float h=dt/(1+drag*dt);
        u+=a*drag*h; v+=b*drag*h; w+=(c*drag-1.635f)*h;
        float prev=z;
        x+=dt*u;y+=dt*v;z+=dt*w;
        float top=sqrtf(.0025f-y*y);
        float r=hypotf(x,y);
        if(z>top && r>.0015f){
            if(prev>top){
                float norm=(x*u+y*v)/r;
                u-=1.9f*norm*x/r;v-=1.9f*norm*y/r;
                x*=.001499f/r;y*=.001499f/r;
            }else{z=top-1e-6f;w=-.9f*fabsf(w);}
        }
        if(z>=.073f)state=1;
        else if(x>=.015f||fabsf(y)>=.0199f||z<=.0201f||x<-.0199f)state=2;
    }
    status[id]=state;
}
