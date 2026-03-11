00000000004027b0 <void linear_accumulate<UpperTriangularArrayRowMajor<std::complex<SuperSIMD<double, 2u> >,
  4027b0:	c5 fb 10 37          	vmovsd (%rdi),%xmm6
  4027b4:	c5 fb 10 7f 08       	vmovsd 0x8(%rdi),%xmm7
  4027b9:	c5 cb 58 ee          	vaddsd %xmm6,%xmm6,%xmm5
  4027bd:	c5 fb 10 77 10       	vmovsd 0x10(%rdi),%xmm6
  4027c2:	c5 c3 58 c7          	vaddsd %xmm7,%xmm7,%xmm0
  4027c6:	c5 fb 10 7f 18       	vmovsd 0x18(%rdi),%xmm7
  4027cb:	48 8d 79 02          	lea    0x2(%rcx),%rdi
  4027cf:	48 83 c1 01          	add    $0x1,%rcx
  4027d3:	c5 fb 10 16          	vmovsd (%rsi),%xmm2
  4027d7:	c5 cb 58 e6          	vaddsd %xmm6,%xmm6,%xmm4
  4027db:	48 0f af f9          	imul   %rcx,%rdi
  4027df:	c5 fb 10 4e 08       	vmovsd 0x8(%rsi),%xmm1
  4027e4:	c5 c3 58 df          	vaddsd %xmm7,%xmm7,%xmm3
  4027e8:	48 8b 32             	mov    (%rdx),%rsi
  4027eb:	c5 eb 58 d2          	vaddsd %xmm2,%xmm2,%xmm2
  4027ef:	c5 f3 58 c9          	vaddsd %xmm1,%xmm1,%xmm1
  4027f3:	48 d1 ef             	shr    %rdi
  4027f6:	48 c1 e7 05          	shl    $0x5,%rdi
  4027fa:	48 01 f7             	add    %rsi,%rdi
  4027fd:	48 39 f7             	cmp    %rsi,%rdi
  402800:	74 56                	je     402858 <void linear_accumulate<
  402802:	c5 db 59 e2          	vmulsd %xmm2,%xmm4,%xmm4
  402806:	48 89 f0             	mov    %rsi,%rax
  402809:	c5 e3 59 d9          	vmulsd %xmm1,%xmm3,%xmm3
  40280d:	c5 d3 59 d2          	vmulsd %xmm2,%xmm5,%xmm2
  402811:	c5 fb 59 c9          	vmulsd %xmm1,%xmm0,%xmm1
  402815:	48 8d 4e 10          	lea    0x10(%rsi),%rcx
  402819:	0f 1f 80 00 00 00 00 	nopl   0x0(%rax)
  402820:	c5 eb 58 00          	vaddsd (%rax),%xmm2,%xmm0
  402824:	48 89 c2             	mov    %rax,%rdx
  402827:	48 83 c0 20          	add    $0x20,%rax
  40282b:	48 29 f2             	sub    %rsi,%rdx
  40282e:	c5 fb 11 40 e0       	vmovsd %xmm0,-0x20(%rax)
  402833:	c5 f3 58 40 e8       	vaddsd -0x18(%rax),%xmm1,%xmm0
  402838:	c5 fb 11 40 e8       	vmovsd %xmm0,-0x18(%rax)
  40283d:	48 39 c7             	cmp    %rax,%rdi
  402840:	c5 db 58 04 0a       	vaddsd (%rdx,%rcx,1),%xmm4,%xmm0
  402845:	c5 fb 11 04 0a       	vmovsd %xmm0,(%rdx,%rcx,1)
  40284a:	c5 e3 58 44 0a 08    	vaddsd 0x8(%rdx,%rcx,1),%xmm3,%xmm0
  402850:	c5 fb 11 44 0a 08    	vmovsd %xmm0,0x8(%rdx,%rcx,1)
  402856:	75 c8                	jne    402820 <void linear_accumulate<
  402858:	f3 c3                	repz retq 
  40285a:	66 0f 1f 44 00 00    	nopw   0x0(%rax,%rax,1)

