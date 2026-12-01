%% iv.m
% Intervalo real [lo, hi] (escalar ou matriz, elemento a elemento).
% Arredondamento externo emulado: cada limite e aberto em 1 ulp
% (iv_round(false) desliga). Isto NAO e arredondamento direcionado de
% hardware (como no INTLAB): e uma emulacao conservadora do envolvimento.
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
classdef iv
    properties
        lo
        hi
    end
    methods


        %% a) Construtor
        function r = iv(a, b)
            if nargin == 0
                r.lo = [];
                r.hi = [];
                return
            end
            if isa(a, 'iv')
                r.lo = a.lo;
                r.hi = a.hi;
                return
            end
            if nargin == 1
                b = a;
            end
            if isa(b, 'iv')
                b = b.hi;
            end
            if ~isequal(size(a), size(b))
                if isscalar(a)
                    a = a * ones(size(b));
                elseif isscalar(b)
                    b = b * ones(size(a));
                else
                    error('iv: dimensoes incompativeis');
                end
            end
            if any(a(:) > b(:))
                error('iv: limite inferior maior que o superior');
            end
            r.lo = a;
            r.hi = b;
        end


        %% b) Acesso e dimensoes
        function r = inf(a)
            r = a.lo;
        end
        function r = sup(a)
            r = a.hi;
        end
        function r = mid(a)
            r = a.lo + 0.5 * (a.hi - a.lo);
        end
        function r = rad(a)
            r = 0.5 * (a.hi - a.lo);
        end
        function r = wid(a)
            r = a.hi - a.lo;
        end
        function varargout = size(a, varargin)
            [varargout{1:max(nargout,1)}] = size(a.lo, varargin{:});
        end
        function r = numel(a, varargin)
            r = numel(a.lo);
        end
        function r = length(a)
            r = length(a.lo);
        end
        function r = ndims(a)
            r = ndims(a.lo);
        end
        function r = isempty(a)
            r = isempty(a.lo);
        end
        function r = isscalar(a)
            r = isscalar(a.lo);
        end
        function r = end(a, k, n)
            if n == 1
                r = numel(a.lo);
            else
                s = size(a.lo);
                r = s(k);
            end
        end
        function r = subsref(a, s)
            switch s(1).type
                case '()'
                    r = iv(a.lo(s(1).subs{:}), a.hi(s(1).subs{:}));
                case '.'
                    r = a.(s(1).subs);
                otherwise
                    error('iv: indexacao nao suportada');
            end
            if numel(s) > 1
                r = subsref(r, s(2:end));
            end
        end
        function a = subsasgn(a, s, b)
            if ~strcmp(s(1).type, '()')
                error('iv: atribuicao nao suportada');
            end
            if ~isa(b, 'iv')
                b = iv(b);
            end
            if isempty(a.lo)
                a.lo = zeros(0);
                a.hi = zeros(0);
            end
            a.lo(s(1).subs{:}) = b.lo;
            a.hi(s(1).subs{:}) = b.hi;
        end
        function r = horzcat(varargin)
            lo = cell(1, nargin);
            hi = cell(1, nargin);
            for k = 1:nargin
                x = iv.cvt(varargin{k});
                lo{k} = x.lo;
                hi{k} = x.hi;
            end
            r = iv(horzcat(lo{:}), horzcat(hi{:}));
        end
        function r = vertcat(varargin)
            lo = cell(1, nargin);
            hi = cell(1, nargin);
            for k = 1:nargin
                x = iv.cvt(varargin{k});
                lo{k} = x.lo;
                hi{k} = x.hi;
            end
            r = iv(vertcat(lo{:}), vertcat(hi{:}));
        end
        function r = transpose(a)
            r = iv(a.lo.', a.hi.');
        end
        function r = ctranspose(a)
            r = iv(a.lo.', a.hi.');
        end
        function r = diag(a, varargin)
            r = iv(diag(a.lo, varargin{:}), diag(a.hi, varargin{:}));
        end


        %% c) Aritmetica basica
        function r = uminus(a)
            r = iv(-a.hi, -a.lo);
        end
        function r = uplus(a)
            r = a;
        end
        function r = plus(a, b)
            a        = iv.cvt(a);
            b        = iv.cvt(b);
            [lo, hi] = iv.out(a.lo + b.lo, a.hi + b.hi);
            r        = iv(lo, hi);
        end
        function r = minus(a, b)
            a        = iv.cvt(a);
            b        = iv.cvt(b);
            [lo, hi] = iv.out(a.lo - b.hi, a.hi - b.lo);
            r        = iv(lo, hi);
        end
        function r = times(a, b)
            a  = iv.cvt(a);
            b  = iv.cvt(b);
            p1 = a.lo .* b.lo;
            p2 = a.lo .* b.hi;
            p3 = a.hi .* b.lo;
            p4 = a.hi .* b.hi;
            % 0*Inf nao gera NaN: trata como 0
            p1(isnan(p1)) = 0;
            p2(isnan(p2)) = 0;
            p3(isnan(p3)) = 0;
            p4(isnan(p4)) = 0;
            lo            = min(min(p1, p2), min(p3, p4));
            hi            = max(max(p1, p2), max(p3, p4));
            [lo, hi]      = iv.out(lo, hi);
            r             = iv(lo, hi);
        end
        function r = rdivide(a, b)
            a = iv.cvt(a);
            b = iv.cvt(b);
            if any(b.lo(:) <= 0 & b.hi(:) >= 0)
                error('iv: divisao por intervalo que contem zero');
            end
            % 1/b e monotono em cada componente quando 0 nao esta em b
            inv_lo           = 1 ./ b.hi;
            inv_hi           = 1 ./ b.lo;
            [inv_lo, inv_hi] = iv.out(inv_lo, inv_hi);
            r                = times(a, iv(inv_lo, inv_hi));
        end
        function r = mtimes(a, b)
            if isscalar(a) || isscalar(b)
                r = times(a, b);
                return
            end
            a       = iv.cvt(a);
            b       = iv.cvt(b);
            [m, n]  = size(a.lo);
            [n2, p] = size(b.lo);
            if n ~= n2
                error('iv: dimensoes incompativeis em mtimes');
            end
            lo = zeros(m, p);
            hi = zeros(m, p);
            for k = 1:n
                ak = iv(a.lo(:, k), a.hi(:, k));
                bk = iv(b.lo(k, :), b.hi(k, :));
                % produto externo por expansao de broadcast
                ak       = iv(repmat(ak.lo, 1, p), repmat(ak.hi, 1, p));
                bk       = iv(repmat(bk.lo, m, 1), repmat(bk.hi, m, 1));
                t        = times(ak, bk);
                lo       = lo + t.lo;
                hi       = hi + t.hi;
                [lo, hi] = iv.out(lo, hi);
            end
            r = iv(lo, hi);
        end
        function r = mrdivide(a, b)
            if ~isscalar(b)
                error('iv: mrdivide so com divisor escalar');
            end
            r = rdivide(a, b);
        end
        function r = sum(a, dim)
            if nargin < 2
                if isvector(a.lo)
                    dim = find(size(a.lo) > 1, 1);
                    if isempty(dim)
                        dim = 1;
                    end
                else
                    dim = 1;
                end
            end
            [lo, hi] = iv.out(sum(a.lo, dim), sum(a.hi, dim));
            r        = iv(lo, hi);
        end


        %% d) Funcoes elementares
        function r = sqr(a)
            m = max(abs(a.lo), abs(a.hi));
            n = min(abs(a.lo), abs(a.hi));
            n(a.lo <= 0 & a.hi >= 0) = 0;
            [lo, hi] = iv.out(n .^ 2, m .^ 2);
            lo(a.lo <= 0 & a.hi >= 0) = 0;
            r = iv(max(lo, 0), hi);
        end
        function r = power(a, n)
            if ~isscalar(n) || n ~= fix(n) || n < 0
                error('iv: potencia deve ser inteiro nao negativo');
            end
            if n == 0
                r = iv(ones(size(a.lo)));
            elseif n == 1
                r = a;
            elseif mod(n, 2) == 0
                m = max(abs(a.lo), abs(a.hi));
                k = min(abs(a.lo), abs(a.hi));
                k(a.lo <= 0 & a.hi >= 0) = 0;
                [lo, hi] = iv.out(k .^ n, m .^ n);
                lo(a.lo <= 0 & a.hi >= 0) = 0;
                r = iv(max(lo, 0), hi);
            else
                [lo, hi] = iv.out(a.lo .^ n, a.hi .^ n);
                r        = iv(lo, hi);
            end
        end
        function r = abs(a)
            m = max(abs(a.lo), abs(a.hi));
            n = min(abs(a.lo), abs(a.hi));
            n(a.lo <= 0 & a.hi >= 0) = 0;
            r = iv(n, m);
        end
        function r = sqrt(a)
            % como no INTLAB, a parte negativa e descartada (dominio de sqrt);
            % so e erro se o intervalo inteiro for negativo
            if any(a.hi(:) < 0)
                error('iv: sqrt de intervalo inteiramente negativo');
            end
            lo0      = max(a.lo, 0);
            [lo, hi] = iv.out(sqrt(lo0), sqrt(a.hi));
            lo(lo0 == 0) = 0;
            r = iv(max(lo, 0), hi);
        end
        function r = exp(a)
            [lo, hi] = iv.out(exp(a.lo), exp(a.hi));
            r        = iv(lo, hi);
        end
        function r = log(a)
            if any(a.lo(:) <= 0)
                error('iv: log de intervalo nao positivo');
            end
            [lo, hi] = iv.out(log(a.lo), log(a.hi));
            r        = iv(lo, hi);
        end
        function r = sin(a)
            r = iv.trig(a, pi / 2);
        end
        function r = cos(a)
            r = iv.trig(a, 0);
        end


        %% e) Operacoes de conjunto
        function r = hull(a, b)
            a = iv.cvt(a);
            b = iv.cvt(b);
            r = iv(min(a.lo, b.lo), max(a.hi, b.hi));
        end
        function r = intersect(a, b)
            a  = iv.cvt(a);
            b  = iv.cvt(b);
            lo = max(a.lo, b.lo);
            hi = min(a.hi, b.hi);
            if any(lo(:) > hi(:))
                error('iv: intersecao vazia');
            end
            r = iv(lo, hi);
        end
        function r = in(x, a)
            a = iv.cvt(a);
            r = x >= a.lo & x <= a.hi;
        end
        function r = lt(a, b)
            a = iv.cvt(a);
            b = iv.cvt(b);
            r = a.hi < b.lo;
        end
        function r = gt(a, b)
            a = iv.cvt(a);
            b = iv.cvt(b);
            r = a.lo > b.hi;
        end
        function disp(a)
            if isscalar(a.lo)
                fprintf('[%.10g, %.10g]\n', a.lo, a.hi);
            else
                fprintf('intervalo %dx%d\n', size(a.lo, 1), size(a.lo, 2));
                disp([a.lo(:), a.hi(:)]);
            end
        end
    end
    methods (Static)
        function r = cvt(x)
            if isa(x, 'iv')
                r = x;
            elseif isreal(x)
                r = iv(x, x);
            else
                error('iv: valor complexo em operacao real');
            end
        end
        function [lo, hi] = out(lo, hi)
            if iv_round()
                lo = lo - eps(lo);
                hi = hi + eps(hi);
            end
        end
        function r = trig(a, fase)
            % fase = posicao do maximo: 0 -> cos, pi/2 -> sin
            if fase == 0
                f1 = cos(a.lo);
                f2 = cos(a.hi);
            else
                f1 = sin(a.lo);
                f2 = sin(a.hi);
            end
            lo = min(f1, f2);
            hi = max(f1, f2);
            % existe maximo (valor 1) em fase + 2*k*pi dentro do intervalo?
            kmax = ceil((a.lo - fase) / (2 * pi));
            hi(fase + kmax * 2 * pi <= a.hi) = 1;
            % existe minimo (valor -1) em fase + pi + 2*k*pi?
            kmin = ceil((a.lo - fase - pi) / (2 * pi));
            lo(fase + pi + kmin * 2 * pi <= a.hi) = -1;
            cheio     = (a.hi - a.lo) >= 2 * pi;
            lo(cheio) = -1;
            hi(cheio) = 1;
            [lo, hi]  = iv.out(lo, hi);
            r         = iv(max(lo, -1), min(hi, 1));
        end
    end
end
