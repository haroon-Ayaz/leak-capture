FROM ubuntu:22.04
ENV DEBIAN_FRONTEND=noninteractive OPENBLAS_NUM_THREADS=1
COPY run/install.sh /tmp/install.sh
RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates curl gnupg lsb-release build-essential \
    && bash /tmp/install.sh && rm -rf /var/lib/apt/lists/*
WORKDIR /project
COPY . .
CMD ["make", "verify"]
