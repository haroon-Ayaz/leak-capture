// Independent dilute reference on a fixed pipe grid, refined near the leak.
__device__ float mainSample(const float *f,float x,float y,float z,int k){
    float a=fminf(519.999f,fmaxf(0,500+x*500));
    float b=fminf(99.999f,fmaxf(0,50+y*1000));
    float c=fminf(99.999f,fmaxf(0,50+z*1000));
    int i=(int)a,j=(int)b,l=(int)c;
    a-=i;b-=j;c-=l;
    float v=0;
    #pragma unroll
    for(int q=0;q<8;q++){
        int id=(((i+(q&1))*101+j+((q>>1)&1))*101+l+(q>>2))*3;
        v+=f[id+k]*(q&1?a:1-a)*(q&2?b:1-b)*(q&4?c:1-c);
    }
    return v;
}
extern "C" __global__ void inlet(const float* base,const float* fine,const float* seeds,float *paths,int *status,int n,int steps,float diameter,float speed,float scale){
    int id=blockDim.x*blockIdx.x+threadIdx.x;
    if(id>=n)return;
    float x=-1.f,y=seeds[id],z=seeds[n+id],u=speed,v=0,w=0;
    float tau=1200*diameter*diameter/.018f;
    int state=0;
    for(int s=0;s<steps;s++){
        long long off=(long long)s*3*n+id;
        paths[off]=x;paths[off+n]=y;paths[off+2*n]=z;
        if(state)continue;
        bool local=fabsf(x)<.0199f && fabsf(y)<.0199f && z>.0201f;
        float gas[3];
        #pragma unroll
        for(int k=0;k<3;k++)gas[k]=local?sample(fine,x,y,z,k):mainSample(base,x,y,z,k);
        float a=gas[0]-u,b=gas[1]-v,c=gas[2]-w;
        float re=diameter*1e6f*sqrtf(a*a+b*b+c*c);
        float drag=(re<1000?1+.15f*powf(re,.687f):.44f*re/24)/tau;
        float travel=local?.00016f:.002f;
        float dt=scale*fminf(.002f/speed,travel/fmaxf(.05f,sqrtf(u*u+v*v+w*w)));
        float h=dt/(1+drag*dt);
        u+=a*drag*h; v+=b*drag*h; w+=(c*drag-1.635f)*h;
        bool inStub=z>0 && y*y+z*z>.0025f;
        x+=dt*u;y+=dt*v;z+=dt*w;
        float r=hypotf(y,z),bore=hypotf(x,y);
        if(r>.05f && (z<0 || bore>.0015f)){
            if(inStub){
                float norm=fmaxf(0,(x*u+y*v)/bore);
                u-=1.9f*norm*x/bore;v-=1.9f*norm*y/bore;
                x*=.001499f/bore;y*=.001499f/bore;
            }else{
                float norm=fmaxf(0,(y*v+z*w)/r);
                v-=1.9f*norm*y/r;w-=1.9f*norm*z/r;
                y*=.049999f/r;z*=.049999f/r;
            }
        }
        if(z>=.073f)state=1;
        else if(x>=.025f)state=2;
        else if(x<-1.f)state=3;
    }
    status[id]=state;
}
