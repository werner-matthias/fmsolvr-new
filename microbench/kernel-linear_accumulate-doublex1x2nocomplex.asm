00000000004027b0 <void linear_accumulate<UpperTriangularArrayRowMajor<SuperSIMD<double, 2u>,
  4027b0:	48 8b 02             	mov    (%rdx),%rax
  4027b3:	48 8d 51 02          	lea    0x2(%rcx),%rdx
  4027b7:	48 83 c1 01          	add    $0x1,%rcx
  4027bb:	48 0f af d1          	imul   %rcx,%rdx
  4027bf:	c5 fb 10 07          	vmovsd (%rdi),%xmm0
  4027c3:	c5 fb 10 16          	vmovsd (%rsi),%xmm2
  4027c7:	c5 fb 10 4e 08       	vmovsd 0x8(%rsi),%xmm1
  4027cc:	c5 fb 58 d8          	vaddsd %xmm0,%xmm0,%xmm3
  4027d0:	c5 fb 10 47 08       	vmovsd 0x8(%rdi),%xmm0
  4027d5:	c5 eb 58 d2          	vaddsd %xmm2,%xmm2,%xmm2
  4027d9:	c5 f3 58 c9          	vaddsd %xmm1,%xmm1,%xmm1
  4027dd:	48 d1 ea             	shr    %rdx
  4027e0:	c5 fb 58 c0          	vaddsd %xmm0,%xmm0,%xmm0
  4027e4:	48 c1 e2 04          	shl    $0x4,%rdx
  4027e8:	48 01 c2             	add    %rax,%rdx
  4027eb:	48 39 c2             	cmp    %rax,%rdx
  4027ee:	74 2c                	je     40281c <void linear_accumulate<
  4027f0:	c5 e3 59 d2          	vmulsd %xmm2,%xmm3,%xmm2
  4027f4:	c5 fb 59 c9          	vmulsd %xmm1,%xmm0,%xmm1
  4027f8:	0f 1f 84 00 00 00 00 	nopl   0x0(%rax,%rax,1)
  4027ff:	00 
  402800:	c5 eb 58 00          	vaddsd (%rax),%xmm2,%xmm0
  402804:	48 83 c0 10          	add    $0x10,%rax
  402808:	c5 fb 11 40 f0       	vmovsd %xmm0,-0x10(%rax)
  40280d:	c5 f3 58 40 f8       	vaddsd -0x8(%rax),%xmm1,%xmm0
  402812:	c5 fb 11 40 f8       	vmovsd %xmm0,-0x8(%rax)
  402817:	48 39 c2             	cmp    %rax,%rdx
  40281a:	75 e4                	jne    402800 <void linear_accumulate<
  40281c:	f3 c3                	repz retq 
  40281e:	66 90                	xchg   %ax,%ax

